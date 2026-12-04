/*
 *  nextpnr -- Next Generation Place and Route
 *
 *  Copyright (c) 2026, Signaloid.
 *
 *  Permission to use, copy, modify, and/or distribute this software for any
 *  purpose with or without fee is hereby granted, provided that the above
 *  copyright notice and this permission notice appear in all copies.
 *
 *  THE SOFTWARE IS PROVIDED "AS IS" AND THE AUTHOR DISCLAIMS ALL WARRANTIES
 *  WITH REGARD TO THIS SOFTWARE INCLUDING ALL IMPLIED WARRANTIES OF
 *  MERCHANTABILITY AND FITNESS. IN NO EVENT SHALL THE AUTHOR BE LIABLE FOR
 *  ANY SPECIAL, DIRECT, INDIRECT, OR CONSEQUENTIAL DAMAGES OR ANY DAMAGES
 *  WHATSOEVER RESULTING FROM LOSS OF USE, DATA OR PROFITS, WHETHER IN AN
 *  ACTION OF CONTRACT, NEGLIGENCE OR OTHER TORTIOUS ACTION, ARISING OUT OF
 *  OR IN CONNECTION WITH THE USE OR PERFORMANCE OF THIS SOFTWARE.
 *
 */

/*
 *  [UxHw-SSTA Modification]
 *
 *  What:  Post-route Statistical Static Timing Analysis pass.
 *
 *  Why:   The standard TimingAnalyser uses delay_t (int for most architectures)
 *         which cannot carry distributional information. This pass reimplements
 *         the forward arrival-time walk using double, which on the Signaloid
 *         SCCE carries full probability distributions. On native hardware,
 *         the double values are ordinary scalars, and the pass produces
 *         results equivalent to the existing analyzer (a useful sanity check).
 *
 *  How:   After deterministic P&R:
 *           1. Init per-port structures from the cell/net graph
 *           2. Extract cell timing arcs, converting DelayQuad → distributional
 *              double via toDistributional()
 *           3. Extract routing delays, converting DelayQuad → distributional
 *              double via toDistributional()
 *           4. Topological sort (using TopoSort<CellPortKey> utility)
 *           5. Forward walk: propagate distributional arrival times
 *           6. Return max arrival at endpoints = critical path delay
 *
 *         The distributional conversion uses the 3σ corner convention:
 *           μ = (min+max)/2,  σ = (max−min)/6
 *         and creates rise/fall 50/50 mixtures (see uxhw_delay_dist.h).
 *
 *  Source:
 *    - nextpnr timing analyzer: common/kernel/timing.cc (algorithm reference)
 *    - UxHw delay helpers: uxhw_delay_dist.h
 *    - [Visw2006] Visweswariah et al., IEEE TCAD 2006
 *    - [Blaauw2008] Blaauw et al., IEEE TCAD 2008
 *    - UxHw API: https://docs.signaloid.io/docs/uxhw-api/
 */

#ifndef SSTA_PASS_H
#define SSTA_PASS_H

#ifdef USE_UXHW

#include "nextpnr.h"
#include "timing.h"
#include "util.h"
#include "uxhw_delay_dist.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <limits>
#include <array>
#include <map>
#include <string>
#include <vector>

#ifndef SignaloidParticleModifier
#define SignaloidParticleModifier ""
#endif

NEXTPNR_NAMESPACE_BEGIN

namespace ssta {

// [UxHw-SSTA Modification] --quantile-grid: keep a value whose quantile grid main() prints last (the first value kept under a name).
static inline void quantile_keep(const char *name, uncertain double value)
{
    for (int k = 0; k < g_ssta_quantile_kept; k++)
        if (std::string(g_ssta_quantile_names[k]) == name)
            return;
    if ((g_ssta_quantile_count > 0) && (g_ssta_quantile_kept < kSstaQuantileMaxKept)) {
        g_ssta_quantile_names[g_ssta_quantile_kept] = name;
        g_ssta_quantile_values[g_ssta_quantile_kept] = value;
        g_ssta_quantile_kept++;
    }
}

// ----------------------------------------------------------------
// Data structures for the distributional timing pass
// ----------------------------------------------------------------

struct SstaArc
{
    enum ArcType
    {
        COMBINATIONAL,
        CLK_TO_Q,
        SETUP,
        HOLD,
        STARTPOINT,
        ENDPOINT,
    };

    ArcType type;
    IdString other_port;
    uncertain double delay; // distributional delay (nanoseconds)
    ClockEdge edge;
    UxHwSstaCanonical record = uxHwSstaCanonicalConstant(0.0); // canonical record of delay
    int local_index = -1; // index of the delay's own local source (--ssta-max sparse)
};

struct SstaPortData
{
    PortType type = PORT_IN;
    std::vector<SstaArc> arcs;
    uncertain double arrival = -std::numeric_limits<double>::infinity();
    bool has_arrival = false;
    uncertain double route_delay = 0.0; // distributional routing delay (nanoseconds)
    UxHwSstaCanonical arrival_record = uxHwSstaCanonicalConstant(0.0);
    UxHwSstaCanonical route_record = uxHwSstaCanonicalConstant(0.0);
    int route_local_index = -1; // index of the routing delay's own local source (--ssta-max sparse)
};

// [UxHw-SSTA Modification] Sparse canonical records (uxhw-sstaMax.h Version 4) of the arrival
// times, for --ssta-max sparse: every element delay's local variation is a source of its own,
// so the records keep the covariance of arrival times that share gates.
struct SstaSparseState
{
    dict<CellPortKey, UxHwSstaSparse> arrivals;
    int next_local_index = 0;
    bool failed = false;

    ~SstaSparseState()
    {
        for (auto &entry : arrivals)
            uxHwSstaSparseFree(&entry.second);
    }

    // arrival[key] = max(arrival[key], next) or next if key has none yet; frees next.
    void max_into(const CellPortKey &key, UxHwSstaSparse &next)
    {
        auto found = arrivals.find(key);
        if (found == arrivals.end()) {
            arrivals[key] = next;
            return;
        }
        UxHwSstaSparse out = uxHwSstaSparseConstant(0.0);
        if (uxHwSstaSparseMax(&out, &found->second, &next, g_ssta_sources, &next_local_index) != 0)
            failed = true;
        uxHwSstaSparseFree(&found->second);
        uxHwSstaSparseFree(&next);
        found->second = out;
    }
};

// [UxHw-SSTA Modification] The endpoints of one clock domain (the capture register's clock net),
// folded with the same max as the critical path: value, record and (sparse) sparse record.
struct SstaDomain
{
    std::string name;
    bool has_value = false;
    uncertain double value = 0.0;
    UxHwSstaCanonical record = uxHwSstaCanonicalConstant(0.0);
    UxHwSstaSparse sparse = uxHwSstaSparseConstant(0.0);
};

// [UxHw-SSTA Modification] One arrival-time max on a value and its canonical record.
// hybrid: theta^2 from the records (uxHwSstaMaxHybrid); pure and sparse: records only, the
// value is a plain double and is not used; every other form: ssta_max() on the values, with the
// record max kept beside it. [Clark1961] [Visw2006]
inline void ssta_max_into(uncertain double &arrival, UxHwSstaCanonical &record, uncertain double next, const UxHwSstaCanonical &next_record)
{
    if (g_ssta_max_form == kSstaMaxFormHybrid) {
        UxHwSstaCanonical out;
        arrival = uxHwSstaMaxHybrid(arrival, next, &record, &next_record, g_ssta_sources, &out);
        record = out;
    } else {
        record = uxHwSstaCanonicalMax(&record, &next_record, g_ssta_sources, nullptr);
        const bool is_record_only = (g_ssta_max_form == kSstaMaxFormPure) || (g_ssta_max_form == kSstaMaxFormSparse);
        arrival = is_record_only ? std::max(arrival, next) : ssta_max(arrival, next);
    }
}

// ----------------------------------------------------------------
// Version 6 (--variation multi-die | spatial, uxhw-sstaMax.h Version 6)
// ----------------------------------------------------------------

inline bool v6_enabled() { return g_ssta_low_voltage.enabled && (g_ssta_low_voltage.die.variation != kUxHwSstaVariationLowVoltage); }

inline bool v6_spatial() { return g_ssta_low_voltage.enabled && (g_ssta_low_voltage.die.variation == kUxHwSstaVariationSpatial); }

// [UxHw-SSTA Modification] The position of the element whose delay is made next (the centre of
// the tile, or the midpoint of a route's driver and sink tiles), in fractions of the larger
// device dimension, and the element's ordinal.
inline void v6_element_at(Context *ctx, BelId a, BelId b)
{
    if (!v6_enabled())
        return;
    const double scale = std::max(ctx->getGridDimX(), ctx->getGridDimY());
    const Loc la = ctx->getBelLocation(a);
    const Loc lb = ctx->getBelLocation(b);
    g_ssta_element_x = 0.5 * (la.x + lb.x + 1.0) / scale;
    g_ssta_element_y = 0.5 * (la.y + lb.y + 1.0) / scale;
    g_ssta_element_ordinal++;
}

// ----------------------------------------------------------------
// Phase 1: Initialize per-port structures
// ----------------------------------------------------------------

inline void init_ports(Context *ctx, dict<CellPortKey, SstaPortData> &ports)
{
    for (auto &cell : ctx->cells) {
        CellInfo *ci = cell.second.get();
        for (auto &port : ci->ports) {
            auto key = CellPortKey(ci->name, port.first);
            auto &data = ports[key];
            data.type = port.second.type;
        }
    }
}

// ----------------------------------------------------------------
// Phase 2: Extract cell timing arcs with distributional delays
// ----------------------------------------------------------------

inline void get_cell_delays(Context *ctx, dict<CellPortKey, SstaPortData> &ports)
{
    for (auto &port : ports) {
        CellInfo *ci = ctx->cells.at(port.first.cell).get();
        auto &pi = ci->ports.at(port.first.port);
        auto &pd = port.second;

        // Skip dangling ports
        if (!pi.net)
            continue;

        int clkInfoCount = 0;
        TimingPortClass cls = ctx->getPortTimingClass(ci, port.first.port, clkInfoCount);
        if (cls == TMG_CLOCK_INPUT || cls == TMG_GEN_CLOCK || cls == TMG_IGNORE)
            continue;

        if (pi.type == PORT_IN) {
            // Register inputs: extract setup/hold arcs
            if (cls == TMG_REGISTER_INPUT) {
                for (int i = 0; i < clkInfoCount; i++) {
                    auto info = ctx->getPortClockingInfo(ci, port.first.port, i);
                    if (!ci->ports.count(info.clock_port) || ci->ports.at(info.clock_port).net == nullptr)
                        continue;
                    // Setup arc: convert DelayPair to distributional double
                    uncertain double setup_delay = make_delay_minmax(info.setup.min_delay, info.setup.max_delay);
                    pd.arcs.push_back({SstaArc::SETUP, info.clock_port, setup_delay, info.edge});
                    // Hold arc
                    uncertain double hold_delay = make_delay_minmax(info.hold.min_delay, info.hold.max_delay);
                    pd.arcs.push_back({SstaArc::HOLD, info.clock_port, hold_delay, info.edge});
                }
            }
            // Asynchronous endpoint
            else if (cls == TMG_ENDPOINT) {
                pd.arcs.push_back({SstaArc::ENDPOINT, IdString(), 0.0, RISING_EDGE});
            }

            // Combinational delay arcs through cell (input → output)
            for (auto &other_port : ci->ports) {
                auto &op = other_port.second;
                if (op.net == nullptr || op.type != PORT_OUT)
                    continue;
                DelayQuad delay;
                bool is_path = ctx->getCellDelay(ci, port.first.port, other_port.first, delay);
                if (is_path) {
                    v6_element_at(ctx, ci->bel, ci->bel);
                    pd.arcs.push_back(
                            {SstaArc::COMBINATIONAL, other_port.first, delay.toDistributional(), RISING_EDGE,
                             delay.toCanonical()});
                }
            }
        } else if (pi.type == PORT_OUT) {
            // Register outputs: extract clock-to-Q arcs
            if (cls == TMG_REGISTER_OUTPUT) {
                for (int i = 0; i < clkInfoCount; i++) {
                    auto info = ctx->getPortClockingInfo(ci, port.first.port, i);
                    if (!ci->ports.count(info.clock_port) || ci->ports.at(info.clock_port).net == nullptr)
                        continue;
                    v6_element_at(ctx, ci->bel, ci->bel);
                    pd.arcs.push_back(
                            {SstaArc::CLK_TO_Q, info.clock_port, info.clockToQ.toDistributional(), info.edge,
                             info.clockToQ.toCanonical()});
                }
            }
            // Asynchronous startpoint
            else if (cls == TMG_STARTPOINT) {
                pd.arcs.push_back({SstaArc::STARTPOINT, IdString(), 0.0, RISING_EDGE});
            }
        }
    }
}

// ----------------------------------------------------------------
// Phase 3: Extract routing delays with distributional conversion
// ----------------------------------------------------------------

inline void get_route_delays(Context *ctx, dict<CellPortKey, SstaPortData> &ports)
{
    for (auto &net : ctx->nets) {
        NetInfo *ni = net.second.get();
        if (ni->driver.cell == nullptr || ni->driver.cell->bel == BelId())
            continue;

        for (auto &usr : ni->users) {
            if (usr.cell->bel == BelId())
                continue;
            auto key = CellPortKey(usr);
            if (ports.count(key)) {
                DelayQuad rdq = ctx->getNetinfoRouteDelayQuad(ni, usr);
                v6_element_at(ctx, ni->driver.cell->bel, usr.cell->bel);
                ports[key].route_delay = rdq.toDistributional();
                ports[key].route_record = rdq.toCanonical();
            }
        }
    }
}

// ----------------------------------------------------------------
// Phase 4: Topological sort
// ----------------------------------------------------------------

inline std::vector<CellPortKey> topo_sort(Context *ctx, dict<CellPortKey, SstaPortData> &ports)
{
    TopoSort<CellPortKey> topo;

    for (auto &port : ports) {
        auto &pd = port.second;
        topo.node(port.first);

        if (pd.type == PORT_IN) {
            // Combinational arcs through cell are edges
            for (auto &arc : pd.arcs) {
                if (arc.type != SstaArc::COMBINATIONAL)
                    continue;
                topo.edge(port.first, CellPortKey(port.first.cell, arc.other_port));
            }
        } else if (pd.type == PORT_OUT) {
            // Routing arcs are edges
            CellInfo *ci = ctx->cells.at(port.first.cell).get();
            const NetInfo *pn = ci->ports.at(port.first.port).net;
            if (pn != nullptr) {
                for (auto &usr : pn->users)
                    topo.edge(port.first, CellPortKey(usr));
            }
        }
    }

    bool no_loops = topo.sort();
    if (!no_loops) {
        log_warning("SSTA: Combinational loops detected; analysis may be inaccurate.\n");
    }

    return std::move(topo.sorted);
}

// ----------------------------------------------------------------
// Phase 5: Forward walk with distributional arrival times
// ----------------------------------------------------------------

inline void walk_forward(Context *ctx, dict<CellPortKey, SstaPortData> &ports,
                         const std::vector<CellPortKey> &topo_order, SstaSparseState *sparse)
{
    const UxHwSstaSparse zero = uxHwSstaSparseConstant(0.0);

    // Initialize startpoints with clock-to-Q distributional delay
    for (auto &port : ports) {
        auto &pd = port.second;
        if (pd.type == PORT_OUT) {
            for (auto &arc : pd.arcs) {
                if (arc.type == SstaArc::CLK_TO_Q || arc.type == SstaArc::STARTPOINT) {
                    pd.arrival = arc.delay;
                    pd.arrival_record = arc.record;
                    pd.has_arrival = true;
                    if (sparse != nullptr) {
                        UxHwSstaSparse start = uxHwSstaSparseConstant(0.0);
                        if (uxHwSstaSparseAddElement(&start, &zero, &arc.record, arc.local_index, g_ssta_sources) != 0)
                            sparse->failed = true;
                        sparse->max_into(port.first, start);
                    }
                    break;
                }
            }
        }
    }

    // Walk forward in topological order
    for (auto &p : topo_order) {
        auto &pd = ports.at(p);
        if (!pd.has_arrival)
            continue;

        if (pd.type == PORT_OUT) {
            // Output port: propagate through net, adding distributional route delay
            CellInfo *ci = ctx->cells.at(p.cell).get();
            const NetInfo *net = ci->ports.at(p.port).net;
            if (net != nullptr) {
                for (auto &usr : net->users) {
                    auto usr_key = CellPortKey(usr);
                    auto &usr_pd = ports.at(usr_key);
                    uncertain double next_arr = pd.arrival + usr_pd.route_delay;
                    UxHwSstaCanonical next_rec = uxHwSstaCanonicalAdd(&pd.arrival_record, &usr_pd.route_record, g_ssta_sources);
                    if (sparse != nullptr) {
                        UxHwSstaSparse next_sparse = uxHwSstaSparseConstant(0.0);
                        if (uxHwSstaSparseAddElement(&next_sparse, &sparse->arrivals.at(p), &usr_pd.route_record,
                                                     usr_pd.route_local_index, g_ssta_sources) != 0)
                            sparse->failed = true;
                        sparse->max_into(usr_key, next_sparse);
                    }
                    if (!usr_pd.has_arrival) {
                        usr_pd.arrival = next_arr;
                        usr_pd.arrival_record = next_rec;
                        usr_pd.has_arrival = true;
                    } else {
                        // [UxHw-SSTA Modification] max per --ssta-max [Clark1961] [Visw2006]
                        ssta_max_into(usr_pd.arrival, usr_pd.arrival_record, next_arr, next_rec);
                    }
                }
            }
        } else if (pd.type == PORT_IN) {
            // Input port: propagate through cell, adding distributional combinational delay
            for (auto &arc : pd.arcs) {
                if (arc.type != SstaArc::COMBINATIONAL)
                    continue;
                auto out_key = CellPortKey(p.cell, arc.other_port);
                auto &out_pd = ports.at(out_key);
                uncertain double next_arr = pd.arrival + arc.delay;
                UxHwSstaCanonical next_rec = uxHwSstaCanonicalAdd(&pd.arrival_record, &arc.record, g_ssta_sources);
                if (sparse != nullptr) {
                    UxHwSstaSparse next_sparse = uxHwSstaSparseConstant(0.0);
                    if (uxHwSstaSparseAddElement(&next_sparse, &sparse->arrivals.at(p), &arc.record, arc.local_index,
                                                 g_ssta_sources) != 0)
                        sparse->failed = true;
                    sparse->max_into(out_key, next_sparse);
                }
                if (!out_pd.has_arrival) {
                    out_pd.arrival = next_arr;
                    out_pd.arrival_record = next_rec;
                    out_pd.has_arrival = true;
                } else {
                    // [UxHw-SSTA Modification] max per --ssta-max [Clark1961] [Visw2006]
                    ssta_max_into(out_pd.arrival, out_pd.arrival_record, next_arr, next_rec);
                }
            }
        }
    }
}

// ----------------------------------------------------------------
// Phase 6: Find critical path delay (max arrival at endpoints)
// ----------------------------------------------------------------

inline uncertain double find_critical_path_delay(dict<CellPortKey, SstaPortData> &ports, UxHwSstaCanonical &max_record,
                                       SstaSparseState *sparse, UxHwSstaSparse &max_sparse)
{
    uncertain double max_arrival = 0.0;
    max_record = uxHwSstaCanonicalConstant(0.0);
    bool found_endpoint = false;

    for (auto &port : ports) {
        auto &pd = port.second;
        if (!pd.has_arrival)
            continue;

        if (pd.type == PORT_IN) {
            // Check if this is an endpoint (register input or primary endpoint)
            for (auto &arc : pd.arcs) {
                if (arc.type == SstaArc::SETUP || arc.type == SstaArc::ENDPOINT) {
                    if (sparse != nullptr) {
                        UxHwSstaSparse next_sparse = uxHwSstaSparseConstant(0.0);
                        if (uxHwSstaSparseCopy(&next_sparse, &sparse->arrivals.at(port.first), g_ssta_sources) != 0)
                            sparse->failed = true;
                        if (!found_endpoint) {
                            max_sparse = next_sparse;
                        } else {
                            UxHwSstaSparse out = uxHwSstaSparseConstant(0.0);
                            if (uxHwSstaSparseMax(&out, &max_sparse, &next_sparse, g_ssta_sources, &sparse->next_local_index) != 0)
                                sparse->failed = true;
                            uxHwSstaSparseFree(&max_sparse);
                            uxHwSstaSparseFree(&next_sparse);
                            max_sparse = out;
                        }
                    }
                    if (!found_endpoint) {
                        max_arrival = pd.arrival;
                        max_record = pd.arrival_record;
                        found_endpoint = true;
                    } else {
                        // [UxHw-SSTA Modification] max per --ssta-max [Clark1961] [Visw2006]
                        ssta_max_into(max_arrival, max_record, pd.arrival, pd.arrival_record);
                    }
                    break;
                }
            }
        }
    }

    return max_arrival;
}

// ----------------------------------------------------------------
// Phase 6b: Critical path of each clock domain (joint outputs)
// ----------------------------------------------------------------

// [UxHw-SSTA Modification] Fold the register endpoints (setup checks) of each capture clock
// domain, with the same max as find_critical_path_delay, and return the two domains whose
// records have the largest means, largest first. Primary-output endpoints have no capture
// clock and are left out.
inline std::vector<SstaDomain> find_domain_critical_paths(Context *ctx, dict<CellPortKey, SstaPortData> &ports,
                                                          SstaSparseState *sparse)
{
    std::map<std::string, SstaDomain> domains;

    for (auto &port : ports) {
        auto &pd = port.second;
        if (!pd.has_arrival || pd.type != PORT_IN)
            continue;
        for (auto &arc : pd.arcs) {
            if (arc.type != SstaArc::SETUP)
                continue;
            CellInfo *ci = ctx->cells.at(port.first.cell).get();
            const NetInfo *clock = ci->ports.at(arc.other_port).net;
            if (clock == nullptr)
                break;
            SstaDomain &domain = domains[clock->name.str(ctx)];
            domain.name = clock->name.str(ctx);
            if (sparse != nullptr) {
                UxHwSstaSparse next_sparse = uxHwSstaSparseConstant(0.0);
                if (uxHwSstaSparseCopy(&next_sparse, &sparse->arrivals.at(port.first), g_ssta_sources) != 0)
                    sparse->failed = true;
                if (!domain.has_value) {
                    domain.sparse = next_sparse;
                } else {
                    UxHwSstaSparse out = uxHwSstaSparseConstant(0.0);
                    if (uxHwSstaSparseMax(&out, &domain.sparse, &next_sparse, g_ssta_sources, &sparse->next_local_index) != 0)
                        sparse->failed = true;
                    uxHwSstaSparseFree(&domain.sparse);
                    uxHwSstaSparseFree(&next_sparse);
                    domain.sparse = out;
                }
            }
            if (!domain.has_value) {
                domain.value = pd.arrival;
                domain.record = pd.arrival_record;
                domain.has_value = true;
            } else {
                // [UxHw-SSTA Modification] max per --ssta-max [Clark1961] [Visw2006]
                ssta_max_into(domain.value, domain.record, pd.arrival, pd.arrival_record);
            }
            break;
        }
    }

    std::vector<SstaDomain> ranked;
    for (auto &entry : domains)
        ranked.push_back(entry.second);
    std::sort(ranked.begin(), ranked.end(),
              [](const SstaDomain &a, const SstaDomain &b) { return a.record.mean > b.record.mean; });
    for (size_t i = 2; i < ranked.size(); i++)
        uxHwSstaSparseFree(&ranked[i].sparse);
    if (ranked.size() > 2)
        ranked.resize(2);
    return ranked;
}

// [UxHw-SSTA Modification] Give every element delay (cell arcs, clock-to-Q, routing) the index of
// its own local source, for the sparse records of --ssta-max sparse.
inline void assign_local_indices(dict<CellPortKey, SstaPortData> &ports, SstaSparseState &sparse)
{
    for (auto &port : ports) {
        auto &pd = port.second;
        for (auto &arc : pd.arcs)
            arc.local_index = sparse.next_local_index++;
        pd.route_local_index = sparse.next_local_index++;
    }
}

// [UxHw-SSTA Modification] One joint record line: mean, sd, sensitivity to G, residual.
inline void print_joint_record(const char *label, const UxHwSstaCanonical &record)
{
    fprintf(stderr, "SSTA joint: %s record: mean=%.9f sd=%.9f sensitivity=%.9f residual=%.9f\n", label, record.mean,
            std::sqrt(uxHwSstaCanonicalVariance(&record, g_ssta_sources)), record.sensitivity[0], record.residual);
}

// ----------------------------------------------------------------
// Low-voltage scenario (--delay-model alpha-power, uxhw-sstaMax.h Version 5)
// ----------------------------------------------------------------

// [UxHw-SSTA Modification] The sparse record of the critical path at a fixed global threshold
// shift g: every element record is conditional on g (make_delay_lowvoltage_record()), so the
// walk carries the local variation only. Returns the folded record's mean and sd.
inline void lv_conditional_walk(Context *ctx, double global_shift, double &mean, double &sd)
{
    const int saved_count = g_ssta_lv_leakage_count;
    g_ssta_lv_has_fixed_global = 1;
    g_ssta_lv_fixed_global = global_shift;

    dict<CellPortKey, SstaPortData> ports;
    init_ports(ctx, ports);
    get_cell_delays(ctx, ports);
    get_route_delays(ctx, ports);
    auto order = topo_sort(ctx, ports);
    SstaSparseState state;
    assign_local_indices(ports, state);
    walk_forward(ctx, ports, order, &state);
    UxHwSstaCanonical record;
    UxHwSstaSparse critical = uxHwSstaSparseConstant(0.0);
    find_critical_path_delay(ports, record, &state, critical);
    const UxHwSstaCanonical folded = uxHwSstaSparseToCanonical(&critical, g_ssta_sources);
    mean = folded.mean;
    sd = std::sqrt(uxHwSstaCanonicalVariance(&folded, g_ssta_sources));
    uxHwSstaSparseFree(&critical);

    g_ssta_lv_has_fixed_global = 0;
    g_ssta_lv_leakage_count = saved_count;
}

inline double lv_normal_cdf(double x, double mean, double sd)
{
    if (!(sd > 0.0))
        return (x >= mean) ? 1.0 : 0.0;
    return 0.5 * std::erfc(-(x - mean) / (sd * std::sqrt(2.0)));
}

// [UxHw-SSTA Modification] --lv-harness: the context of the one-input PropagateFunction whose
// callback evaluates, at one value g of the global source, the conditional distribution of D
// (the sparse walk at g: N(m, s^2)) and of L (N(l, sl^2), the mean over the elements), and
// returns probabilities and moments that are functions of g only. Their means over the global
// source are the answers.
struct LvHarness
{
    Context *ctx = nullptr;
    int elements = 0;
    int grid = 201;
    double delay_low = 0.0, delay_high = 0.0, leakage_low = 0.0, leakage_high = 0.0;
};

static LvHarness g_lv_harness;

inline double lv_grid_delay(int k)
{
    const LvHarness &h = g_lv_harness;
    return h.delay_low + (h.delay_high - h.delay_low) * k / (h.grid - 1);
}

inline double lv_grid_leakage(int k)
{
    const LvHarness &h = g_lv_harness;
    return h.leakage_low * std::pow(h.leakage_high / h.leakage_low, (double)k / (h.grid - 1));
}

inline size_t lv_harness_outputs()
{
    const SstaLowVoltageSettings &lv = g_ssta_low_voltage;
    return 2 * (size_t)g_lv_harness.grid + (size_t)(lv.delayLimitCount * lv.leakageLimitCount) + 7;
}

inline void lv_leakage_given(double global_shift, int elements, double &mean, double &sd)
{
    UxHwSstaLowVoltageMoments moments;
    if (uxHwSstaLowVoltageConditional(&g_ssta_low_voltage.physics, global_shift, &moments) != 0 || elements <= 0) {
        mean = 0.0;
        sd = 0.0;
        return;
    }
    mean = moments.leakageMean;
    sd = std::sqrt(moments.leakageVariance / elements);
}

// [UxHw-SSTA Modification] Every harness answer at one global shift g, in the output order of
// lv_harness_outputs(). The conditional walk runs once per distinct g (a cache keyed by g), so the
// one-output PropagateFunction calls below, one per answer, walk once per particle of G in total.
inline void lv_harness_answers(double g, std::vector<double> &output)
{
    const SstaLowVoltageSettings &lv = g_ssta_low_voltage;
    const LvHarness &h = g_lv_harness;
    static std::map<double, std::array<double, 4>> cache;
    auto found = cache.find(g);
    if (found == cache.end()) {
        double m, s, l, sl;
        lv_conditional_walk(h.ctx, g, m, s);
        lv_leakage_given(g, h.elements, l, sl);
        found = cache.emplace(g, std::array<double, 4>{m, s, l, sl}).first;
    }
    const double m = found->second[0], s = found->second[1], l = found->second[2], sl = found->second[3];

    output.clear();
    for (int i = 0; i < h.grid; i++)
        output.push_back(lv_normal_cdf(lv_grid_delay(i), m, s));
    for (int i = 0; i < h.grid; i++)
        output.push_back(lv_normal_cdf(lv_grid_leakage(i), l, sl));
    for (int i = 0; i < lv.delayLimitCount; i++)
        for (int j = 0; j < lv.leakageLimitCount; j++)
            output.push_back(lv_normal_cdf(lv.delayLimits[i], m, s) * lv_normal_cdf(lv.leakageLimits[j], l, sl));

    double revenue = 0.0;
    if (lv.hasRevenue) {
        // Bin b: f in [bins[b], bins[b + 1]) (the top bin is open), D = 1000 / f.
        for (int b = 0; b < kLowVoltageBins; b++) {
            const double upper_delay = 1000.0 / lv.frequencyBins[b];
            const double lower_delay = (b + 1 < kLowVoltageBins) ? 1000.0 / lv.frequencyBins[b + 1] : 0.0;
            const double probability = lv_normal_cdf(upper_delay, m, s) - lv_normal_cdf(lower_delay, m, s);
            revenue += lv.prices[b] * probability;
        }
        revenue *= lv_normal_cdf(lv.leakageReject, l, sl);
    }
    double inverse = 0.0, inverse_square = 0.0;
    for (int i = 0; i < kUxHwSstaLowVoltageNodes; i++) {
        const double f = 1000.0 / (m + s * kUxHwSstaLowVoltageHermiteNode[i]);
        inverse += kUxHwSstaLowVoltageHermiteWeight[i] * f;
        inverse_square += kUxHwSstaLowVoltageHermiteWeight[i] * f * f;
    }
    const double tail[7] = {revenue, m, m * m + s * s, inverse, inverse_square, l, l * l + sl * sl};
    for (int i = 0; i < 7; i++)
        output.push_back(tail[i]);
}

// One answer (index *args) at g = input[0]. PropagateFunction with more than one output stops on
// C0Pro-L+ (one input, 7 outputs, 2026-10-29), so each call returns a single output.
static void lv_harness_callback(void *args, double *input, size_t input_size, double *output, size_t output_size)
{
    (void)input_size;
    static std::vector<double> answers;
    const size_t index = *(const size_t *)args;
    lv_harness_answers(input[0], answers);
    if (output_size > 0)
        output[0] = (index < answers.size()) ? answers[index] : 0.0;
}

// [UxHw-SSTA Modification] The low-voltage outputs of one analysis: the leakage L, the sample
// line (particle values), on UxHw cores the Ux strings and moments of D, f and L, the conditional
// records at --lv-global-points, and the --lv-harness answers.
inline uncertain double lv_report(uncertain double critical_delay, uncertain double global_source, const UxHwSstaCanonical &record)
{
    const SstaLowVoltageSettings &lv = g_ssta_low_voltage;
    const UxHwSstaLowVoltage *physics = &lv.physics;
    const int elements = g_ssta_lv_leakage_count;
    const bool is_record_only = (g_ssta_max_form == kSstaMaxFormPure) || (g_ssta_max_form == kSstaMaxFormSparse);
    const bool is_uxhw = ssta_lv_is_uxhw();
    UxHwSstaLowVoltageMoments local = {};
    if (uxHwSstaLowVoltageConditional(physics, 0.0, &local) != 0) {
        // [UxHw-SSTA Modification] Vth reaches the supply at a quadrature node: no local leakage moments,
        // as in lv_leakage_given().
        local.leakageMean = 0.0;
        local.leakageVariance = 0.0;
    }

    uncertain double local_leakage = 1.0;
    if (elements > 0) {
        if ((lv.leakageLocal == kLowVoltageLeakageLocalSum) && !is_record_only)
            local_leakage = g_ssta_lv_leakage_sum / elements;
        else
            local_leakage = UxHwDoubleGaussDist(local.leakageMean, std::sqrt(local.leakageVariance / elements));
    }
    const uncertain double leakage = uxHwSstaLowVoltageLeakageFactorUncertain(physics, global_source) * local_leakage;
    g_ssta_lv_last_leakage = leakage;

    fprintf(stderr,
            "SSTA lowvoltage: sample G=%" SignaloidParticleModifier ".9g D=%" SignaloidParticleModifier
            ".9g L=%" SignaloidParticleModifier ".9g\n",
            global_source, critical_delay, leakage);
    fprintf(stderr, "SSTA lowvoltage: record: mean=%" SignaloidParticleModifier ".12g sd=%" SignaloidParticleModifier ".12g sensitivity=%" SignaloidParticleModifier ".12g residual=%" SignaloidParticleModifier ".12g\n", record.mean,
            std::sqrt(uxHwSstaCanonicalVariance(&record, g_ssta_sources)), record.sensitivity[0], record.residual);
    fprintf(stderr,
            "SSTA lowvoltage: elements=%d vdd=%" SignaloidParticleModifier ".6g vth0=%" SignaloidParticleModifier ".6g alpha=%" SignaloidParticleModifier ".6g sigma-global=%" SignaloidParticleModifier ".6g mixture-delta=%" SignaloidParticleModifier ".6g "
            "sigma-local=%" SignaloidParticleModifier ".6g slope-factor=%" SignaloidParticleModifier ".6g thermal-voltage=%" SignaloidParticleModifier ".6g truncation=%" SignaloidParticleModifier ".6g leakage-local=%s\n",
            elements, physics->supplyVoltage, physics->thresholdVoltage, physics->alpha, physics->sigmaGlobal,
            physics->mixtureDelta, physics->sigmaLocal, physics->slopeFactor, physics->thermalVoltage,
            physics->truncation,
            ((lv.leakageLocal == kLowVoltageLeakageLocalSum) && !is_record_only) ? "sum" : "clt");
    if (!is_uxhw)
        return leakage;
    {
        const uncertain double frequency = 1000.0 / critical_delay;
        const uncertain double log_leakage = uxHwSstaLogUncertain(leakage);
        fprintf(stderr, "SSTA lowvoltage: D = %" SignaloidUncertainModifier "lf\n", critical_delay);
        fprintf(stderr, "SSTA lowvoltage: f = %" SignaloidUncertainModifier "lf\n", frequency);
        fprintf(stderr, "SSTA lowvoltage: L = %" SignaloidUncertainModifier "lf\n", leakage);
        fprintf(stderr, "SSTA lowvoltage: G = %" SignaloidUncertainModifier "lf\n", global_source);
        quantile_keep("D", critical_delay);
        quantile_keep("f", frequency);
        quantile_keep("L", leakage);
        quantile_keep("G", global_source);
        fprintf(stderr,
                "SSTA lowvoltage: moments: meanD=%" SignaloidParticleModifier ".9g varD=%" SignaloidParticleModifier
                ".9g meanL=%" SignaloidParticleModifier ".9g varL=%" SignaloidParticleModifier
                ".9g varLogL=%" SignaloidParticleModifier ".9g varDplusLogL=%" SignaloidParticleModifier
                ".9g varDplusL=%" SignaloidParticleModifier ".9g varDplusG=%" SignaloidParticleModifier
                ".9g varG=%" SignaloidParticleModifier ".9g\n",
                UxHwDoubleNthMoment(critical_delay, 1), UxHwDoubleNthMoment(critical_delay, 2),
                UxHwDoubleNthMoment(leakage, 1), UxHwDoubleNthMoment(leakage, 2), UxHwDoubleNthMoment(log_leakage, 2),
                UxHwDoubleNthMoment(critical_delay + log_leakage, 2), UxHwDoubleNthMoment(critical_delay + leakage, 2),
                UxHwDoubleNthMoment(critical_delay + global_source, 2), UxHwDoubleNthMoment(global_source, 2));
    }
    return leakage;
}

// [UxHw-SSTA Modification] --lv-global-points and --lv-harness (sparse form only).
inline void lv_conditional_outputs(Context *ctx, uncertain double global_source)
{
    const SstaLowVoltageSettings &lv = g_ssta_low_voltage;
    const UxHwSstaLowVoltage *physics = &lv.physics;
    const int elements = g_ssta_lv_leakage_count;

    if (g_ssta_max_form != kSstaMaxFormSparse) {
        if ((lv.globalPointCount > 0) || lv.harness)
            log_warning("SSTA: --lv-global-points and --lv-harness need --ssta-max sparse; skipped.\n");
        return;
    }

    for (int i = 0; i < lv.globalPointCount; i++) {
        double m, s, l, sl;
        const clock_t start = clock();
        lv_conditional_walk(ctx, lv.globalPoints[i], m, s);
        lv_leakage_given(lv.globalPoints[i], elements, l, sl);
        fprintf(stderr,
                "SSTA lowvoltage node: g=%" SignaloidParticleModifier ".12g mean=%" SignaloidParticleModifier
                ".12g sd=%" SignaloidParticleModifier ".12g leakageMean=%" SignaloidParticleModifier
                ".12g leakageSd=%" SignaloidParticleModifier ".12g cpu=%" SignaloidParticleModifier ".6g\n",
                lv.globalPoints[i], m, s, l, sl, (double)(clock() - start) / CLOCKS_PER_SEC);
    }

    if (!lv.harness)
        return;

    LvHarness &h = g_lv_harness;
    h.ctx = ctx;
    h.elements = elements;
    {
        const double reach = std::fabs(physics->mixtureDelta) + 5.0 * physics->sigmaGlobal;
        double m_low, s_low, m_high, s_high, l_low, sl_low, l_high, sl_high;
        lv_conditional_walk(ctx, -reach, m_low, s_low);
        lv_conditional_walk(ctx, reach, m_high, s_high);
        lv_leakage_given(-reach, elements, l_low, sl_low);
        lv_leakage_given(reach, elements, l_high, sl_high);
        h.delay_low = m_low - 6.0 * s_low;
        h.delay_high = m_high + 6.0 * s_high;
        h.leakage_low = std::fmax(l_high - 6.0 * sl_high, 0.5 * l_high);
        h.leakage_high = l_low + 6.0 * sl_low;
    }
    const size_t count = lv_harness_outputs();
    std::vector<uncertain double> outputs(count, 0.0);
    uncertain double input[1] = {global_source};
    const clock_t harness_start = clock();
    for (size_t index = 0; index < count; index++) {
        size_t argument = index;
        UxHwDoublePropagateFunction(lv_harness_callback, &argument, input, 1, &outputs[index], 1);
    }
    fprintf(stderr, "SSTA harness: cpu=%" SignaloidParticleModifier ".6g\n",
            (double)(clock() - harness_start) / CLOCKS_PER_SEC);

    fprintf(stderr, "SSTA harness: grid=%d elements=%d delayLimits=%d leakageLimits=%d revenue=%d\n", h.grid, elements,
            lv.delayLimitCount, lv.leakageLimitCount, lv.hasRevenue);
    size_t k = 0;
    for (int i = 0; i < h.grid; i++, k++)
        fprintf(stderr, "SSTA harness: dcdf %.12g %" SignaloidParticleModifier ".12g\n", lv_grid_delay(i),
                UxHwDoubleNthMoment(outputs[k], 1));
    for (int i = 0; i < h.grid; i++, k++)
        fprintf(stderr, "SSTA harness: lcdf %.12g %" SignaloidParticleModifier ".12g\n", lv_grid_leakage(i),
                UxHwDoubleNthMoment(outputs[k], 1));
    for (int i = 0; i < lv.delayLimitCount; i++)
        for (int j = 0; j < lv.leakageLimitCount; j++, k++)
            fprintf(stderr, "SSTA harness: joint %.12g %.12g %" SignaloidParticleModifier ".12g\n", lv.delayLimits[i],
                    lv.leakageLimits[j], UxHwDoubleNthMoment(outputs[k], 1));
    static const char *const names[7] = {"revenue", "meanD", "meanD2", "meanF", "meanF2", "meanL", "meanL2"};
    for (int i = 0; i < 7; i++, k++)
        fprintf(stderr, "SSTA harness: %s %" SignaloidParticleModifier ".12g\n", names[i],
                UxHwDoubleNthMoment(outputs[k], 1));
}

// [UxHw-SSTA Modification] The record node: the first `conditioned` die sources fixed at the
// point's values, the other active ones free (linear, at their means), and with --variation
// spatial every retained field component free. point == nullptr: record A, every source free,
// Taylor at the means.
inline void v6_set_node(const UxHwSstaDiePoint *point, int conditioned, bool taylor)
{
    const UxHwSstaLowVoltage *lv = &g_ssta_low_voltage.physics;
    const UxHwSstaDie *die = &g_ssta_low_voltage.die;
    const int active = uxHwSstaDieActive(die);
    UxHwSstaDieNode &node = g_ssta_die_node;
    int next = 0;
    for (int j = 0; j < kUxHwSstaDieMaxSources; j++) {
        node.value[j] = uxHwSstaDieNominal(die, j);
        node.slot[j] = -1;
    }
    for (int j = 0; j < active; j++) {
        if (point != nullptr && j < conditioned) {
            node.value[j] = point->value[j];
        } else {
            double mean, sd;
            uxHwSstaDieMoments(lv, die, j, &mean, &sd);
            node.value[j] = mean;
            node.slot[j] = next++;
        }
    }
    node.fieldSlot = -1;
    node.fieldComponents = 0;
    node.fieldFixed = 0;
    if (v6_spatial()) {
        // Version 7: points of tensor:K:P and smolyak:L:P fix the first P components (point->value[1..P]).
        if (point != nullptr && conditioned > 1)
            node.fieldFixed = std::min(conditioned - 1, g_ssta_field.components);
        for (int k = 0; k < node.fieldFixed; k++)
            node.fieldUnit[k] = point->value[1 + k];
        node.fieldSlot = next;
        node.fieldComponents = g_ssta_field.components - node.fieldFixed;
        next += node.fieldComponents;
    }
    node.isTaylor = taylor ? 1 : 0;
    g_ssta_sources = std::max(1, next);
}

// [UxHw-SSTA Modification] One-time set-up: the field (cells, principal components) and its
// buffers.
inline void v6_setup(Context *ctx)
{
    static bool done = false;
    if (done || !v6_enabled())
        return;
    done = true;
    const UxHwSstaDie *die = &g_ssta_low_voltage.die;
    const double scale = std::max(ctx->getGridDimX(), ctx->getGridDimY());
    const int grid = v6_spatial() ? die->fieldGrid : 1;
    if (uxHwSstaFieldBuild(&g_ssta_field, grid, ctx->getGridDimX() / scale, ctx->getGridDimY() / scale, die->fieldSigma,
                           die->fieldLambda, v6_spatial() ? die->fieldComponents : 1) != 0)
        log_error("SSTA: out of memory building the field.\n");
    g_ssta_cell_values = (uncertain double *)calloc(g_ssta_field.cells, sizeof(double));
    g_ssta_cell_counts = (int *)calloc(g_ssta_field.cells, sizeof(int));
    g_ssta_field_units = (uncertain double *)calloc(g_ssta_field.cells, sizeof(double));
    if (!v6_spatial())
        return;
    const int cells = g_ssta_field.cells;
    fprintf(stderr, "SSTA v6 field: grid=%d cells=%d components=%d width=%" SignaloidParticleModifier ".9g height=%" SignaloidParticleModifier ".9g sigma=%" SignaloidParticleModifier ".9g lambda=%" SignaloidParticleModifier ".9g\n", grid,
            cells, g_ssta_field.components, g_ssta_field.width, g_ssta_field.height, die->fieldSigma, die->fieldLambda);
    std::string line;
    char buffer[64];
    for (int k = 0; k < cells; k++) {
        snprintf(buffer, sizeof(buffer), "%s%" SignaloidParticleModifier ".12g", k ? "," : "", g_ssta_field.eigenvalue[k]);
        line += buffer;
    }
    fprintf(stderr, "SSTA v6 eigenvalues: %s\n", line.c_str());
    for (int c = 0; c < cells; c++) {
        line.clear();
        for (int k = 0; k < g_ssta_field.components; k++) {
            snprintf(buffer, sizeof(buffer), "%s%" SignaloidParticleModifier ".10g", k ? "," : "", g_ssta_field.loading[c * cells + k]);
            line += buffer;
        }
        fprintf(stderr, "SSTA v6 loading: cell=%d %s\n", c, line.c_str());
    }
}

// [UxHw-SSTA Modification] --endpoints: three register endpoints chosen once from the record
// means of the first analysis (deterministic: the records do not depend on UxHw values or
// samples): E1 the latest; Ec the latest in another tile within 0.15 of E1; Ef the latest at
// distance >= 0.5 from E1 (>= 0.3 if none), both on nets other than E1's; distances in
// fractions of the larger device dimension.
struct V6Endpoints
{
    bool chosen = false;
    bool valid = false;
    CellPortKey port[3];
    double x[3] = {0, 0, 0}, y[3] = {0, 0, 0}, mean[3] = {0, 0, 0};
};

static V6Endpoints g_v6_endpoints;

inline void v6_choose_endpoints(Context *ctx, dict<CellPortKey, SstaPortData> &ports)
{
    V6Endpoints &e = g_v6_endpoints;
    if (e.chosen || !g_ssta_low_voltage.endpoints)
        return;
    e.chosen = true;
    struct Candidate
    {
        CellPortKey port;
        IdString cell;
        const NetInfo *net;
        double x, y, mean;
    };
    std::vector<Candidate> candidates;
    const double scale = std::max(ctx->getGridDimX(), ctx->getGridDimY());
    for (auto &port : ports) {
        auto &pd = port.second;
        if (!pd.has_arrival || pd.type != PORT_IN)
            continue;
        for (auto &arc : pd.arcs) {
            if (arc.type != SstaArc::SETUP)
                continue;
            CellInfo *ci = ctx->cells.at(port.first.cell).get();
            if (ci->bel == BelId())
                break;
            const Loc l = ctx->getBelLocation(ci->bel);
            candidates.push_back({port.first, port.first.cell, ci->ports.at(port.first.port).net, (l.x + 0.5) / scale,
                                  (l.y + 0.5) / scale, pd.arrival_record.mean});
            break;
        }
    }
    if (candidates.empty())
        return;
    std::sort(candidates.begin(), candidates.end(), [](const Candidate &a, const Candidate &b) {
        if (a.mean != b.mean)
            return a.mean > b.mean;
        return a.port.cell < b.port.cell || (a.port.cell == b.port.cell && a.port.port < b.port.port);
    });
    const Candidate &first = candidates[0];
    int near = -1, far = -1;
    // Near: another tile within 0.15, driven by another net (so not the same signal fanned out
    // to two pins); far: distance >= 0.5 (>= 0.3 if none), another net.
    for (double limit : {0.5, 0.3}) {
        for (size_t i = 1; i < candidates.size() && far < 0; i++) {
            const double d = std::hypot(candidates[i].x - first.x, candidates[i].y - first.y);
            if (d >= limit && candidates[i].net != first.net)
                far = (int)i;
        }
        if (far >= 0)
            break;
    }
    for (size_t i = 1; i < candidates.size() && near < 0; i++) {
        const double d = std::hypot(candidates[i].x - first.x, candidates[i].y - first.y);
        if (d > 1e-9 && d <= 0.15 && candidates[i].net != first.net)
            near = (int)i;
    }
    if (near < 0 || far < 0) {
        log_warning("SSTA: --endpoints: no near or far endpoint found; endpoint outputs skipped.\n");
        return;
    }
    const int chosen[3] = {0, near, far};
    for (int k = 0; k < 3; k++) {
        const Candidate &c = candidates[chosen[k]];
        e.port[k] = c.port;
        e.x[k] = c.x;
        e.y[k] = c.y;
        e.mean[k] = c.mean;
    }
    e.valid = true;
    static const char *const names[3] = {"E1", "Ec", "Ef"};
    for (int k = 0; k < 3; k++)
        fprintf(stderr, "SSTA v6 endpoint: %s port=%s.%s x=%" SignaloidParticleModifier ".6g y=%" SignaloidParticleModifier ".6g recordMean=%" SignaloidParticleModifier ".9g distance=%" SignaloidParticleModifier ".6g\n", names[k],
                e.port[k].cell.c_str(ctx), e.port[k].port.c_str(ctx), e.x[k], e.y[k], e.mean[k],
                std::hypot(e.x[k] - e.x[0], e.y[k] - e.y[0]));
}

inline std::string v6_list(const double *values, int count, const char *format = "%" SignaloidParticleModifier ".10g")
{
    std::string line;
    char buffer[64];
    for (int i = 0; i < count; i++) {
        snprintf(buffer, sizeof(buffer), format, values[i]);
        if (i)
            line += ",";
        line += buffer;
    }
    return line;
}

inline void v6_print_record(const char *prefix, const char *label, const UxHwSstaCanonical &record)
{
    fprintf(stderr, "SSTA v6 %s: %s mean=%" SignaloidParticleModifier ".12g sd=%" SignaloidParticleModifier ".12g residual=%" SignaloidParticleModifier ".12g sensitivity=%s\n", prefix, label, record.mean,
            std::sqrt(uxHwSstaCanonicalVariance(&record, g_ssta_sources)), record.residual,
            v6_list(record.sensitivity, g_ssta_sources).c_str());
}

// [UxHw-SSTA Modification] The records of a sparse walk: D (the critical path) and, with
// --endpoints, E1, Ec, Ef and their covariances (shared sources and shared local terms).
inline void v6_print_sparse(const char *prefix, const UxHwSstaSparse &critical, SstaSparseState *state)
{
    v6_print_record(prefix, "D", uxHwSstaSparseToCanonical(&critical, g_ssta_sources));
    const V6Endpoints &e = g_v6_endpoints;
    if (!e.valid || state == nullptr)
        return;
    static const char *const names[3] = {"E1", "Ec", "Ef"};
    const UxHwSstaSparse *records[3];
    for (int k = 0; k < 3; k++) {
        records[k] = &state->arrivals.at(e.port[k]);
        v6_print_record(prefix, names[k], uxHwSstaSparseToCanonical(records[k], g_ssta_sources));
    }
    fprintf(stderr, "SSTA v6 %s: covariance E1,Ec=%" SignaloidParticleModifier ".12g E1,Ef=%" SignaloidParticleModifier ".12g Ec,Ef=%" SignaloidParticleModifier ".12g D,E1=%" SignaloidParticleModifier ".12g\n", prefix,
            uxHwSstaSparseCovariance(records[0], records[1], g_ssta_sources),
            uxHwSstaSparseCovariance(records[0], records[2], g_ssta_sources),
            uxHwSstaSparseCovariance(records[1], records[2], g_ssta_sources),
            uxHwSstaSparseCovariance(&critical, records[0], g_ssta_sources));
}

// [UxHw-SSTA Modification] One sparse record walk at the current node (g_ssta_die_node,
// g_ssta_die_has_node = 1): every element record conditional on (or linear in) the node's die
// sources. Prints the records with the given prefix.
inline void v6_node_walk(Context *ctx, const char *prefix, double *mean = nullptr, double *sd = nullptr)
{
    const int saved_count = g_ssta_lv_leakage_count;
    g_ssta_die_has_node = 1;
    g_ssta_element_ordinal = 0;

    dict<CellPortKey, SstaPortData> ports;
    init_ports(ctx, ports);
    get_cell_delays(ctx, ports);
    get_route_delays(ctx, ports);
    auto order = topo_sort(ctx, ports);
    SstaSparseState state;
    assign_local_indices(ports, state);
    walk_forward(ctx, ports, order, &state);
    UxHwSstaCanonical record;
    UxHwSstaSparse critical = uxHwSstaSparseConstant(0.0);
    find_critical_path_delay(ports, record, &state, critical);
    if (prefix != nullptr)
        v6_print_sparse(prefix, critical, &state);
    if (mean != nullptr && sd != nullptr) {
        const UxHwSstaCanonical folded = uxHwSstaSparseToCanonical(&critical, g_ssta_sources);
        *mean = folded.mean;
        *sd = std::sqrt(uxHwSstaCanonicalVariance(&folded, g_ssta_sources));
    }
    uxHwSstaSparseFree(&critical);

    g_ssta_die_has_node = 0;
    g_ssta_lv_leakage_count = saved_count;
}

// [UxHw-SSTA Modification] --die-nodes (sparse form only): the record walk at every die point.
inline void v6_node_outputs(Context *ctx)
{
    const SstaLowVoltageSettings &lv = g_ssta_low_voltage;
    if (!lv.hasDieNodes)
        return;
    if (g_ssta_max_form != kSstaMaxFormSparse) {
        log_warning("SSTA: --die-nodes needs --ssta-max sparse; skipped.\n");
        return;
    }
    UxHwSstaDiePoint *points = nullptr;
    int conditioned = 0;
    const int count = uxHwSstaDiePoints(&lv.physics, &lv.die, lv.dieNodes, &conditioned, &points);
    if (count < 0) {
        free(points);
        log_error("SSTA: invalid --die-nodes '%s'.\n", lv.dieNodes);
    }
    const UxHwSstaDieNode saved_node = g_ssta_die_node;
    const int saved_sources = g_ssta_sources;
    const int active = uxHwSstaDieActive(&lv.die);
    const int shown = std::max(active, conditioned);
    fprintf(stderr, "SSTA v6 nodes: specification=%s count=%d conditioned=%d active=%d\n", lv.dieNodes, count, conditioned,
            active);
    const clock_t all_start = clock();
    for (int i = 0; i < count; i++) {
        const clock_t start = clock();
        v6_set_node(&points[i], conditioned, false);
        gUxHwSstaDieDroppedWeight = 0.0;
        fprintf(stderr, "SSTA v6 node: index=%d component=%d unit=%s value=%s\n", i, points[i].component,
                v6_list(points[i].unit, shown, "%" SignaloidParticleModifier ".17g").c_str(), v6_list(points[i].value, shown, "%" SignaloidParticleModifier ".17g").c_str());
        v6_node_walk(ctx, "node");
        fprintf(stderr, "SSTA v6 node: index=%d cpu=%" SignaloidParticleModifier ".6g\n", i,
                (double)(clock() - start) / CLOCKS_PER_SEC);
        if (gUxHwSstaDieDroppedWeight > 0.0) {
            fprintf(stderr, "SSTA v6 guard: index=%d dropped-weight=%" SignaloidParticleModifier ".6g\n", i,
                    gUxHwSstaDieDroppedWeight);
        }
    }
    fprintf(stderr, "SSTA v6 nodes: cpu=%" SignaloidParticleModifier ".6g\n",
            (double)(clock() - all_start) / CLOCKS_PER_SEC);
    free(points);
    g_ssta_die_node = saved_node;
    g_ssta_sources = saved_sources;
}

// [UxHw-SSTA Modification] The standardised sources of the final step of the record-only
// forms: (x_j - mean_j) / sd_j of each active die source (UxHw values; the threshold keeps its
// mixture shape, as in Version 5), then the field components Z_k.
inline std::vector<uncertain double> v6_final_sources()
{
    const UxHwSstaLowVoltage *lv = &g_ssta_low_voltage.physics;
    const UxHwSstaDie *die = &g_ssta_low_voltage.die;
    const int active = uxHwSstaDieActive(die);
    std::vector<uncertain double> sources(std::max(1, g_ssta_sources), 0.0);
    for (int j = 0; j < active; j++) {
        double mean, sd;
        uxHwSstaDieMoments(lv, die, j, &mean, &sd);
        sources[j] = (sd > 0.0) ? (g_ssta_die_values[j] - mean) / sd : 0.0;
    }
    if (v6_spatial())
        for (int k = 0; k < g_ssta_field.components; k++)
            sources[active + k] = g_ssta_field_units[k];
    return sources;
}

// [UxHw-SSTA Modification] The relative leakage L of the record-only forms: the die factor (with
// --variation spatial the mean over the cells, weighted by their element counts) times the mean
// of the elements' local factors exp(-l / (n vT)) as one Gaussian (its exact mean, and its
// variance over the element count).
inline uncertain double v6_record_leakage(int elements)
{
    const UxHwSstaLowVoltage *lv = &g_ssta_low_voltage.physics;
    const UxHwSstaDie *die = &g_ssta_low_voltage.die;
    const int active = uxHwSstaDieActive(die);
    uncertain double base = 0.0;
    if (v6_spatial()) {
        for (int c = 0; c < g_ssta_field.cells; c++)
            if (g_ssta_cell_counts[c] > 0)
                base = base + ((double)g_ssta_cell_counts[c] / elements) *
                                      uxHwSstaDieLeakageFactorUncertain(lv, die, g_ssta_die_values, active,
                                                               g_ssta_global_source + g_ssta_cell_values[c]);
    } else if (die->extraThreshold && active > kUxHwSstaDieFirstExtra) {
        // Version 7: each group's elements take their group's threshold shift.
        for (int g = 0; g < active - kUxHwSstaDieFirstExtra; g++)
            if (g_ssta_group_counts[g] > 0)
                base = base + ((double)g_ssta_group_counts[g] / elements) *
                                      uxHwSstaDieLeakageFactorUncertain(lv, die, g_ssta_die_values, active,
                                                               g_ssta_global_source + uxHwSstaDieGroupShiftUncertain(die, g_ssta_die_values, active, g));
    } else {
        base = uxHwSstaDieLeakageFactorUncertain(lv, die, g_ssta_die_values, active, g_ssta_global_source);
    }
    const uncertain double s = lv->sigmaLocal / uxHwSstaDieLeakageScaleUncertain(lv, die, g_ssta_die_values, active);
    const uncertain double mean = uxHwSstaExpUncertain(0.5 * s * s);
    const uncertain double variance = uxHwSstaExpUncertain(2.0 * s * s) - uxHwSstaExpUncertain(s * s);
    return base * (mean + uxHwSstaSqrtUncertain(variance / std::max(1, elements)) * UxHwDoubleGaussDist(0.0, 1.0));
}

// [UxHw-SSTA Modification] --lv-harness with --variation multi-die: a UxHwDoublePropagateFunction
// with one input per active die source (their UxHw values), whose callback runs the record walk
// with every die source fixed at the input values (D | x ~ N(m, s^2)) and evaluates L | x in
// closed form (the die factor times the local factors' mean, sd over the element count). Each
// call returns one answer, in the order of Version 5's harness (distribution functions of D and
// L on --lv-harness-grid points, the joint grid, revenue and moments); their means over the die
// sources are the answers. The walk runs once per distinct input vector (cached).
struct V6Harness
{
    Context *ctx = nullptr;
    int elements = 0;
    int grid = 201;
    int active = 1;
    double delay_low = 0.0, delay_high = 0.0, leakage_low = 0.0, leakage_high = 0.0;
};

static V6Harness g_v6_harness;

inline void v6_leakage_given(const double *value, int active, int elements, double &mean, double &sd)
{
    const UxHwSstaLowVoltage *lv = &g_ssta_low_voltage.physics;
    const UxHwSstaDie *die = &g_ssta_low_voltage.die;
    double base = 0.0;
    if (die->extraThreshold && active > kUxHwSstaDieFirstExtra && elements > 0) {
        for (int g = 0; g < active - kUxHwSstaDieFirstExtra; g++)
            base += ((double)g_ssta_group_counts[g] / elements) *
                    uxHwSstaDieLeakageFactor(lv, die, value, active, value[kUxHwSstaDieThreshold] + uxHwSstaDieGroupShift(die, value, active, g));
    } else {
        base = uxHwSstaDieLeakageFactor(lv, die, value, active, value[kUxHwSstaDieThreshold]);
    }
    const double s = lv->sigmaLocal / uxHwSstaDieLeakageScale(lv, die, value, active);
    mean = base * std::exp(0.5 * s * s);
    sd = base * std::sqrt((std::exp(2.0 * s * s) - std::exp(s * s)) / std::max(1, elements));
}

inline void v6_harness_answers(const double *x, std::vector<double> &output)
{
    const SstaLowVoltageSettings &lv = g_ssta_low_voltage;
    const V6Harness &h = g_v6_harness;
    static std::map<std::vector<double>, std::array<double, 4>> cache;
    const std::vector<double> key(x, x + h.active);
    auto found = cache.find(key);
    if (found == cache.end()) {
        UxHwSstaDiePoint point;
        point.component = -1;
        for (int j = 0; j < kUxHwSstaDieMaxSources; j++) {
            point.unit[j] = 0.0;
            point.value[j] = (j < h.active) ? x[j] : uxHwSstaDieNominal(&lv.die, j);
        }
        const UxHwSstaDieNode saved_node = g_ssta_die_node;
        const int saved_sources = g_ssta_sources;
        double m, s, l, sl;
        v6_set_node(&point, h.active, false);
        v6_node_walk(h.ctx, nullptr, &m, &s);
        g_ssta_die_node = saved_node;
        g_ssta_sources = saved_sources;
        v6_leakage_given(point.value, h.active, h.elements, l, sl);
        found = cache.emplace(key, std::array<double, 4>{m, s, l, sl}).first;
    }
    const double m = found->second[0], s = found->second[1], l = found->second[2], sl = found->second[3];
    output.clear();
    for (int i = 0; i < h.grid; i++)
        output.push_back(lv_normal_cdf(h.delay_low + (h.delay_high - h.delay_low) * i / (h.grid - 1), m, s));
    for (int i = 0; i < h.grid; i++)
        output.push_back(
                lv_normal_cdf(h.leakage_low * std::pow(h.leakage_high / h.leakage_low, (double)i / (h.grid - 1)), l, sl));
    for (int i = 0; i < lv.delayLimitCount; i++)
        for (int j = 0; j < lv.leakageLimitCount; j++)
            output.push_back(lv_normal_cdf(lv.delayLimits[i], m, s) * lv_normal_cdf(lv.leakageLimits[j], l, sl));
    double revenue = 0.0;
    if (lv.hasRevenue) {
        for (int b = 0; b < kLowVoltageBins; b++) {
            const double upper_delay = 1000.0 / lv.frequencyBins[b];
            const double lower_delay = (b + 1 < kLowVoltageBins) ? 1000.0 / lv.frequencyBins[b + 1] : 0.0;
            revenue += lv.prices[b] * (lv_normal_cdf(upper_delay, m, s) - lv_normal_cdf(lower_delay, m, s));
        }
        revenue *= lv_normal_cdf(lv.leakageReject, l, sl);
    }
    double inverse = 0.0, inverse_square = 0.0;
    for (int i = 0; i < kUxHwSstaLowVoltageNodes; i++) {
        const double f = 1000.0 / (m + s * kUxHwSstaLowVoltageHermiteNode[i]);
        inverse += kUxHwSstaLowVoltageHermiteWeight[i] * f;
        inverse_square += kUxHwSstaLowVoltageHermiteWeight[i] * f * f;
    }
    const double tail[7] = {revenue, m, m * m + s * s, inverse, inverse_square, l, l * l + sl * sl};
    for (int i = 0; i < 7; i++)
        output.push_back(tail[i]);
}

static void v6_harness_callback(void *args, double *input, size_t input_size, double *output, size_t output_size)
{
    (void)input_size;
    static std::vector<double> answers;
    const size_t index = *(const size_t *)args;
    v6_harness_answers(input, answers);
    if (output_size > 0)
        output[0] = (index < answers.size()) ? answers[index] : 0.0;
}

inline void v6_harness(Context *ctx, const UxHwSstaCanonical &record)
{
    const SstaLowVoltageSettings &lv = g_ssta_low_voltage;
    if (!lv.harness || lv.die.variation != kUxHwSstaVariationMultiDie)
        return;
    if (g_ssta_max_form != kSstaMaxFormSparse) {
        log_warning("SSTA: --lv-harness needs --ssta-max sparse; skipped.\n");
        return;
    }
    V6Harness &h = g_v6_harness;
    h.ctx = ctx;
    h.elements = g_ssta_lv_leakage_count;
    h.grid = lv.harnessGrid;
    h.active = uxHwSstaDieActive(&lv.die);
    // Grids: D over record A's mean +- 7 sd; L over exp(ln L(mean) +- 7 s), s from the Taylor
    // sensitivities of ln L to the die sources.
    {
        const double sd = std::sqrt(uxHwSstaCanonicalVariance(&record, g_ssta_sources));
        double value[kUxHwSstaDieMaxSources], spread = 0.0, l0, sl0;
        for (int j = 0; j < kUxHwSstaDieMaxSources; j++)
            value[j] = g_ssta_die_node.value[j];
        v6_leakage_given(value, h.active, h.elements, l0, sl0);
        for (int j = 0; j < h.active; j++) {
            double mean, sdj, high, low, unused;
            uxHwSstaDieMoments(&lv.physics, &lv.die, j, &mean, &sdj);
            value[j] = mean + 1e-4 * sdj;
            v6_leakage_given(value, h.active, h.elements, high, unused);
            value[j] = mean - 1e-4 * sdj;
            v6_leakage_given(value, h.active, h.elements, low, unused);
            value[j] = mean;
            spread += std::pow((std::log(high) - std::log(low)) / 2e-4, 2.0);
        }
        spread = std::sqrt(spread);
        h.delay_low = std::max(1e-3, record.mean - 7.0 * sd);
        h.delay_high = record.mean + 7.0 * sd;
        h.leakage_low = l0 * std::exp(-7.0 * spread);
        h.leakage_high = l0 * std::exp(7.0 * spread);
    }
    const size_t count = 2 * (size_t)h.grid + (size_t)(lv.delayLimitCount * lv.leakageLimitCount) + 7;
    std::vector<uncertain double> outputs(count, 0.0);
    std::vector<uncertain double> inputs(g_ssta_die_values, g_ssta_die_values + h.active);
    const clock_t harness_start = clock();
    for (size_t index = 0; index < count; index++) {
        size_t argument = index;
        UxHwDoublePropagateFunction(v6_harness_callback, &argument, inputs.data(), h.active, &outputs[index], 1);
    }
    fprintf(stderr, "SSTA harness: cpu=%" SignaloidParticleModifier ".6g\n",
            (double)(clock() - harness_start) / CLOCKS_PER_SEC);
    fprintf(stderr, "SSTA harness: grid=%d elements=%d delayLimits=%d leakageLimits=%d revenue=%d inputs=%d\n", h.grid,
            h.elements, lv.delayLimitCount, lv.leakageLimitCount, lv.hasRevenue, h.active);
    size_t k = 0;
    for (int i = 0; i < h.grid; i++, k++)
        fprintf(stderr, "SSTA harness: dcdf %.12g %" SignaloidParticleModifier ".12g\n",
                h.delay_low + (h.delay_high - h.delay_low) * i / (h.grid - 1), UxHwDoubleNthMoment(outputs[k], 1));
    for (int i = 0; i < h.grid; i++, k++)
        fprintf(stderr, "SSTA harness: lcdf %.12g %" SignaloidParticleModifier ".12g\n",
                h.leakage_low * std::pow(h.leakage_high / h.leakage_low, (double)i / (h.grid - 1)),
                UxHwDoubleNthMoment(outputs[k], 1));
    for (int i = 0; i < lv.delayLimitCount; i++)
        for (int j = 0; j < lv.leakageLimitCount; j++, k++)
            fprintf(stderr, "SSTA harness: joint %.12g %.12g %" SignaloidParticleModifier ".12g\n", lv.delayLimits[i],
                    lv.leakageLimits[j], UxHwDoubleNthMoment(outputs[k], 1));
    static const char *const names[7] = {"revenue", "meanD", "meanD2", "meanF", "meanF2", "meanL", "meanL2"};
    for (int i = 0; i < 7; i++, k++)
        fprintf(stderr, "SSTA harness: %s %" SignaloidParticleModifier ".12g\n", names[i],
                UxHwDoubleNthMoment(outputs[k], 1));
}

// [UxHw-SSTA Modification] The Version 6 outputs of one analysis: L, the sample line, on UxHw
// cores the Ux strings and moments of D, f, L and the endpoints, the record A and the node walks
// (sparse form), and the harness.
inline uncertain double v6_report(Context *ctx, dict<CellPortKey, SstaPortData> &ports, uncertain double critical_delay,
                        const UxHwSstaSparse &critical_sparse, SstaSparseState *state, const std::vector<uncertain double> &sources)
{
    const SstaLowVoltageSettings &lv = g_ssta_low_voltage;
    const int elements = g_ssta_lv_leakage_count;
    const bool is_record_only = (g_ssta_max_form == kSstaMaxFormPure) || (g_ssta_max_form == kSstaMaxFormSparse);
    const bool is_uxhw = ssta_lv_is_uxhw();
    const V6Endpoints &e = g_v6_endpoints;

    uncertain double leakage;
    if (!is_record_only && lv.leakageLocal == kLowVoltageLeakageLocalSum && elements > 0)
        leakage = g_ssta_lv_leakage_sum / elements;
    else
        leakage = v6_record_leakage(elements);
    g_ssta_lv_last_leakage = leakage;

    // Endpoint values: the walk's arrivals; record-only forms: the final step of each record.
    uncertain double ends[3] = {0.0, 0.0, 0.0};
    if (e.valid) {
        for (int k = 0; k < 3; k++) {
            const SstaPortData &pd = ports.at(e.port[k]);
            ends[k] = pd.arrival;
            if (g_ssta_max_form == kSstaMaxFormPure)
                ends[k] = uxHwSstaCanonicalToDistribution(&pd.arrival_record, g_ssta_sources, sources.data());
        }
        if (g_ssta_max_form == kSstaMaxFormSparse && state != nullptr) {
            uncertain double unused;
            uxHwSstaSparsePairToDistributions(&state->arrivals.at(e.port[0]), &state->arrivals.at(e.port[1]),
                                              g_ssta_sources, 0, sources.data(), &ends[0], &ends[1]);
            uxHwSstaSparsePairToDistributions(&state->arrivals.at(e.port[0]), &state->arrivals.at(e.port[2]),
                                              g_ssta_sources, 0, sources.data(), &unused, &ends[2]);
        }
    }

    fprintf(stderr,
            "SSTA v6 sample: D=%" SignaloidParticleModifier ".9g L=%" SignaloidParticleModifier
            ".9g G=%" SignaloidParticleModifier ".9g",
            critical_delay, leakage, g_ssta_global_source);
    if (e.valid)
        fprintf(stderr,
                " E1=%" SignaloidParticleModifier ".9g Ec=%" SignaloidParticleModifier ".9g Ef=%" SignaloidParticleModifier
                ".9g",
                ends[0], ends[1], ends[2]);
    fprintf(stderr, "\n");

    static bool printed = false;
    if (!printed) {
        printed = true;
        const UxHwSstaDie *die = &lv.die;
        fprintf(stderr,
                "SSTA v6: variation=%s sources=%d elements=%d vdd=%" SignaloidParticleModifier ".6g droop-median=%" SignaloidParticleModifier ".6g droop-log-sigma=%" SignaloidParticleModifier ".6g "
                "temperature=%" SignaloidParticleModifier ".6g..%" SignaloidParticleModifier ".6g reference=%" SignaloidParticleModifier ".6g mobility-exponent=%" SignaloidParticleModifier ".6g threshold-temperature-coefficient=%" SignaloidParticleModifier ".6g "
                "length-sigma=%" SignaloidParticleModifier ".6g threshold-roll-off=%" SignaloidParticleModifier ".6g extra-sigma=%" SignaloidParticleModifier ".6g field-sigma=%" SignaloidParticleModifier ".6g field-lambda=%" SignaloidParticleModifier ".6g "
                "field-grid=%d field-components=%d record-sources=%d\n",
                die->variation == kUxHwSstaVariationSpatial ? "spatial" : "multi-die", uxHwSstaDieActive(die), elements,
                lv.physics.supplyVoltage, die->droopMedian, die->droopLogSigma, die->temperatureLow, die->temperatureHigh,
                die->temperatureReference, die->mobilityExponent, die->thresholdTemperatureCoefficient, die->lengthSigma,
                die->thresholdRollOff, die->extraSigma, die->fieldSigma, die->fieldLambda, die->fieldGrid,
                g_ssta_field.components, g_ssta_sources);
        if (die->extraThreshold && uxHwSstaDieActive(die) > kUxHwSstaDieFirstExtra) {
            std::vector<double> groups(uxHwSstaDieActive(die) - kUxHwSstaDieFirstExtra);
            for (size_t g = 0; g < groups.size(); g++)
                groups[g] = g_ssta_group_counts[g];
            fprintf(stderr, "SSTA v6 groups: counts=%s\n",
                    v6_list(groups.data(), (int)groups.size(), "%" SignaloidParticleModifier ".0f").c_str());
        }
        if (v6_spatial()) {
            std::vector<double> counts(g_ssta_field.cells);
            for (int c = 0; c < g_ssta_field.cells; c++)
                counts[c] = g_ssta_cell_counts[c];
            fprintf(stderr, "SSTA v6 cells: counts=%s\n", v6_list(counts.data(), g_ssta_field.cells, "%" SignaloidParticleModifier ".0f").c_str());
        }
        if (g_ssta_max_form == kSstaMaxFormSparse)
            v6_print_sparse("record", critical_sparse, state);
    }

    if (is_uxhw) {
        const uncertain double frequency = 1000.0 / critical_delay;
        const uncertain double log_leakage = uxHwSstaLogUncertain(leakage);
        fprintf(stderr, "SSTA lowvoltage: D = %" SignaloidUncertainModifier "lf\n", critical_delay);
        fprintf(stderr, "SSTA lowvoltage: f = %" SignaloidUncertainModifier "lf\n", frequency);
        fprintf(stderr, "SSTA lowvoltage: L = %" SignaloidUncertainModifier "lf\n", leakage);
        fprintf(stderr, "SSTA lowvoltage: G = %" SignaloidUncertainModifier "lf\n", g_ssta_global_source);
        quantile_keep("D", critical_delay);
        quantile_keep("f", frequency);
        quantile_keep("L", leakage);
        quantile_keep("G", g_ssta_global_source);
        fprintf(stderr,
                "SSTA lowvoltage: moments: meanD=%" SignaloidParticleModifier ".9g varD=%" SignaloidParticleModifier
                ".9g meanL=%" SignaloidParticleModifier ".9g varL=%" SignaloidParticleModifier
                ".9g varLogL=%" SignaloidParticleModifier ".9g varDplusLogL=%" SignaloidParticleModifier ".9g\n",
                UxHwDoubleNthMoment(critical_delay, 1), UxHwDoubleNthMoment(critical_delay, 2),
                UxHwDoubleNthMoment(leakage, 1), UxHwDoubleNthMoment(leakage, 2), UxHwDoubleNthMoment(log_leakage, 2),
                UxHwDoubleNthMoment(critical_delay + log_leakage, 2));
        if (e.valid) {
            fprintf(stderr, "SSTA v6 endpoints: E1 = %" SignaloidUncertainModifier "lf\n", ends[0]);
            fprintf(stderr, "SSTA v6 endpoints: Ec = %" SignaloidUncertainModifier "lf\n", ends[1]);
            fprintf(stderr, "SSTA v6 endpoints: Ef = %" SignaloidUncertainModifier "lf\n", ends[2]);
            quantile_keep("E1", ends[0]);
            quantile_keep("Ec", ends[1]);
            quantile_keep("Ef", ends[2]);
            fprintf(stderr,
                    "SSTA v6 endpoints: moments: varE1=%" SignaloidParticleModifier ".9g varEc=%" SignaloidParticleModifier
                    ".9g varEf=%" SignaloidParticleModifier ".9g varE1plusEc=%" SignaloidParticleModifier
                    ".9g varE1plusEf=%" SignaloidParticleModifier ".9g\n",
                    UxHwDoubleNthMoment(ends[0], 2), UxHwDoubleNthMoment(ends[1], 2), UxHwDoubleNthMoment(ends[2], 2),
                    UxHwDoubleNthMoment(ends[0] + ends[1], 2), UxHwDoubleNthMoment(ends[0] + ends[2], 2));
        }
    }
    v6_node_outputs(ctx);
    if (g_ssta_max_form == kSstaMaxFormSparse)
        v6_harness(ctx, uxHwSstaSparseToCanonical(&critical_sparse, g_ssta_sources));
    return leakage;
}

} // namespace ssta

// ----------------------------------------------------------------
// Public API: Run SSTA analysis on a placed-and-routed context
// ----------------------------------------------------------------

/*
 *  [UxHw-SSTA Modification]
 *
 *  What:  Run a post-route SSTA forward pass and return the critical path
 *         delay in nanoseconds.
 *
 *  Why:   On the SCCE, the returned double carries the full probability
 *         distribution of the critical path delay, reflecting process
 *         variation in all cell and routing delays. On native hardware,
 *         it returns a scalar double — either a single MC sample (with
 *         the UxHw compat library) or the same result as the existing
 *         timing analyzer (useful sanity check).
 *
 *  How:   Mirrors the forward walk of TimingAnalyser but uses double
 *         instead of delay_t. Converts each DelayQuad to a distributional
 *         double at the injection point. The max at convergent nodes is
 *         ssta_max() (uxhw_delay_dist.h), selected by --ssta-max: std::max
 *         (a particle branch, which returns one input), Clark's moments as a
 *         Gaussian, or the canonical tightness form (uxhw-sstaMax.h).
 *
 *  Source:
 *    - Algorithm reference: common/kernel/timing.cc walk_forward()
 *    - UxHw API: https://docs.signaloid.io/docs/uxhw-api/
 */
inline uncertain double run_ssta_analysis(Context *ctx)
{
    dict<CellPortKey, ssta::SstaPortData> ports;

    // [UxHw-SSTA Modification] The die-wide source G of --rho: one value per analysis,
    // shared by every element delay (one UxHw ancestor; one sample per Monte Carlo run).
    g_ssta_global_source = ((g_ssta_max_form == kSstaMaxFormPure) || (g_ssta_max_form == kSstaMaxFormSparse))
                                   ? 0.0
                                   : UxHwDoubleGaussDist(0.0, 1.0);

    // [UxHw-SSTA Modification] --delay-model alpha-power: G is the global threshold shift in
    // volts (a two-component mixture, uxhw-sstaMax.h Version 5), for every form; the element
    // leakage factors accumulate during the extraction below.
    if (g_ssta_low_voltage.enabled) {
        g_ssta_lv_leakage_sum = 0.0;
        g_ssta_lv_leakage_count = 0;
        g_ssta_lv_has_fixed_global = 0;
        g_ssta_global_source = ssta_lv_global_source();
    }

    // [UxHw-SSTA Modification] Version 6: the field (once), the die sources of this analysis,
    // and record A's node (every die source and field component linear, Taylor at the means).
    if (ssta::v6_enabled()) {
        ssta::v6_setup(ctx);
        ssta_v6_die_sources();
        ssta::v6_set_node(nullptr, 0, true);
        g_ssta_die_has_node = 0;
    }
    g_ssta_element_ordinal = 0;

    // Phase 1: Initialize per-port structures
    ssta::init_ports(ctx, ports);

    // Phase 2: Extract cell timing arcs with distributional delays
    ssta::get_cell_delays(ctx, ports);

    // Phase 3: Extract routing delays with distributional conversion
    ssta::get_route_delays(ctx, ports);

    // Phase 4: Topological sort
    auto topo_order = ssta::topo_sort(ctx, ports);

    // [UxHw-SSTA Modification] --ssta-max sparse: sparse records beside the records.
    const bool is_sparse = (g_ssta_max_form == kSstaMaxFormSparse);
    const bool is_record_only = (g_ssta_max_form == kSstaMaxFormPure) || is_sparse;
    ssta::SstaSparseState sparse_state;
    ssta::SstaSparseState *sparse = is_sparse ? &sparse_state : nullptr;
    if (is_sparse)
        ssta::assign_local_indices(ports, sparse_state);

    // Phase 5: Forward walk with distributional arrival times
    ssta::walk_forward(ctx, ports, topo_order, sparse);

    // Phase 6: Find critical path delay
    UxHwSstaCanonical critical_record;
    UxHwSstaSparse critical_sparse = uxHwSstaSparseConstant(0.0);
    uncertain double critical_delay = ssta::find_critical_path_delay(ports, critical_record, sparse, critical_sparse);

    // Phase 6b: the critical path of each of the two clock domains with the largest delays
    std::vector<ssta::SstaDomain> domains = ssta::find_domain_critical_paths(ctx, ports, sparse);

    // [UxHw-SSTA Modification] Pure canonical SSTA: the result is the final record's
    // distribution, built with UxHw from fresh unit sources: d0 + a G + r R for gaussian
    // sources, F(G) * D_L for lognormal sources (uxhw-sstaMax.h Version 3).
    // --ssta-max sparse: the same final step on the sparse record, folded to one residual.
    // Low-voltage scenario: the record's unit global source is the physical G over its sd, so
    // the final distribution keeps G's mixture shape and shares G with the leakage.
    const double lv_global_sd = std::sqrt(uxHwSstaLowVoltageGlobalVariance(&g_ssta_low_voltage.physics));
    // Version 6: the standardised die sources and the field components (v6_final_sources()).
    const std::vector<uncertain double> sources =
            ssta::v6_enabled()
                    ? ssta::v6_final_sources()
                    : std::vector<uncertain double>{!is_record_only ? 0.0
                                          : g_ssta_low_voltage.enabled
                                                  ? ((lv_global_sd > 0.0) ? g_ssta_global_source / lv_global_sd : 0.0)
                                                  : UxHwDoubleGaussDist(0.0, 1.0)};
    const bool is_lognormal = (g_dist_model == kDistModelLognormal) && !g_ssta_low_voltage.enabled;
    if (is_record_only) {
        const UxHwSstaCanonical final_record =
                is_sparse ? uxHwSstaSparseToCanonical(&critical_sparse, g_ssta_sources) : critical_record;
        critical_delay = is_lognormal ? uxHwSstaCanonicalToLognormalDistribution(&final_record, g_ssta_sources, sources.data())
                                      : uxHwSstaCanonicalToDistribution(&final_record, g_ssta_sources, sources.data());
    }
    if (is_sparse) {
        const UxHwSstaCanonical folded = uxHwSstaSparseToCanonical(&critical_sparse, g_ssta_sources);
        log_info("SSTA: sparse record: mean=%.9f ns, std=%.9f ns, sensitivity=%.9f, residual=%.9f, local sources=%d\n",
                 folded.mean, std::sqrt(uxHwSstaCanonicalVariance(&folded, g_ssta_sources)), folded.sensitivity[0],
                 folded.residual, sparse_state.next_local_index);
    }

    // [UxHw-SSTA Modification] Low-voltage outputs: leakage, Ux strings, conditional records.
    if (g_ssta_low_voltage.enabled) {
        // The record of the critical path: the folded sparse record (sparse), else the one-source
        // record, both from the element records linearised at Vth0.
        const UxHwSstaCanonical lv_record =
                is_sparse ? uxHwSstaSparseToCanonical(&critical_sparse, g_ssta_sources) : critical_record;
        if (ssta::v6_enabled()) {
            ssta::v6_choose_endpoints(ctx, ports);
            ssta::v6_report(ctx, ports, critical_delay, critical_sparse, sparse, sources);
        } else {
            ssta::lv_report(critical_delay, g_ssta_global_source, lv_record);
            ssta::lv_conditional_outputs(ctx, g_ssta_global_source);
        }
    }

    // [UxHw-SSTA Modification] Joint outputs: D1 and D2, the critical paths of the two clock
    // domains, and M = max(D1, D2), all from the same analysis, so on UxHw they share G and every
    // element delay. Each line is printed to stderr; on UxHw the values carry Ux strings.
    //   particle, clark, canonical, hybrid, propagate: the domain folds; M by the same max.
    //   pure: D1, D2 from their records with the same UxHw G; M from the record max.
    //   sparse: D1, D2 from the sparse records (uxHwSstaSparsePairToDistributions); M from the
    //           sparse record max.
    // The variances come from UxHwDoubleNthMoment, so Var(D1 - D2) carries the covariance of
    // D1 and D2 as the core tracks it.
    if (domains.size() == 2) {
        uncertain double d1 = domains[0].value;
        uncertain double d2 = domains[1].value;
        UxHwSstaCanonical max_record = domains[0].record;
        uncertain double joint_max = domains[0].value;
        UxHwSstaSparse max_sparse = uxHwSstaSparseConstant(0.0);

        if (is_sparse) {
            if (uxHwSstaSparseMax(&max_sparse, &domains[0].sparse, &domains[1].sparse, g_ssta_sources,
                                  &sparse_state.next_local_index) != 0)
                sparse_state.failed = true;
            max_record = uxHwSstaCanonicalMax(&domains[0].record, &domains[1].record, g_ssta_sources, nullptr);
            uxHwSstaSparsePairToDistributions(&domains[0].sparse, &domains[1].sparse, g_ssta_sources, is_lognormal, sources.data(),
                                              &d1, &d2);
            const UxHwSstaCanonical folded = uxHwSstaSparseToCanonical(&max_sparse, g_ssta_sources);
            joint_max = is_lognormal ? uxHwSstaCanonicalToLognormalDistribution(&folded, g_ssta_sources, sources.data())
                                     : uxHwSstaCanonicalToDistribution(&folded, g_ssta_sources, sources.data());
        } else if (g_ssta_max_form == kSstaMaxFormPure) {
            max_record = uxHwSstaCanonicalMax(&domains[0].record, &domains[1].record, g_ssta_sources, nullptr);
            for (int k = 0; k < 2; k++) {
                const uncertain double value = is_lognormal
                                             ? uxHwSstaCanonicalToLognormalDistribution(&domains[k].record, g_ssta_sources, sources.data())
                                             : uxHwSstaCanonicalToDistribution(&domains[k].record, g_ssta_sources, sources.data());
                (k == 0 ? d1 : d2) = value;
            }
            joint_max = is_lognormal ? uxHwSstaCanonicalToLognormalDistribution(&max_record, g_ssta_sources, sources.data())
                                     : uxHwSstaCanonicalToDistribution(&max_record, g_ssta_sources, sources.data());
        } else {
            // [UxHw-SSTA Modification] max per --ssta-max [Clark1961] [Visw2006]
            ssta::ssta_max_into(joint_max, max_record, domains[1].value, domains[1].record);
        }

        fprintf(stderr, "SSTA joint: D1 domain=%s\n", domains[0].name.c_str());
        fprintf(stderr, "SSTA joint: D2 domain=%s\n", domains[1].name.c_str());
        ssta::print_joint_record("D1", domains[0].record);
        ssta::print_joint_record("D2", domains[1].record);
        ssta::print_joint_record("M", max_record);
        fprintf(stderr, "SSTA joint: record covariance=%.9f\n",
                uxHwSstaCanonicalCovariance(&domains[0].record, &domains[1].record, g_ssta_sources));
        if (is_sparse) {
            const UxHwSstaCanonical s1 = uxHwSstaSparseToCanonical(&domains[0].sparse, g_ssta_sources);
            const UxHwSstaCanonical s2 = uxHwSstaSparseToCanonical(&domains[1].sparse, g_ssta_sources);
            const UxHwSstaCanonical sm = uxHwSstaSparseToCanonical(&max_sparse, g_ssta_sources);
            ssta::print_joint_record("D1 sparse", s1);
            ssta::print_joint_record("D2 sparse", s2);
            ssta::print_joint_record("M sparse", sm);
            fprintf(stderr, "SSTA joint: sparse covariance=%.9f local covariance=%.9f\n",
                    uxHwSstaSparseCovariance(&domains[0].sparse, &domains[1].sparse, g_ssta_sources),
                    uxHwSstaLocalDot(&domains[0].sparse.local, &domains[1].sparse.local));
        }
        fprintf(stderr, "SSTA joint: D1 = %" SignaloidUncertainModifier ".9f\n", d1);
        fprintf(stderr, "SSTA joint: D2 = %" SignaloidUncertainModifier ".9f\n", d2);
        fprintf(stderr, "SSTA joint: M = %" SignaloidUncertainModifier ".9f\n", joint_max);
        ssta::quantile_keep("D1", d1);
        ssta::quantile_keep("D2", d2);
        ssta::quantile_keep("M", joint_max);
        {
            const uncertain double f1 = 1000.0 / d1;
            const uncertain double f2 = 1000.0 / d2;
            fprintf(stderr,
                    "SSTA joint: moments: varD1=%" SignaloidParticleModifier ".9g varD2=%" SignaloidParticleModifier
                    ".9g varDiff=%" SignaloidParticleModifier ".9g varF1=%" SignaloidParticleModifier
                    ".9g varF2=%" SignaloidParticleModifier ".9g varFDiff=%" SignaloidParticleModifier ".9g\n",
                    UxHwDoubleNthMoment(d1, 2), UxHwDoubleNthMoment(d2, 2), UxHwDoubleNthMoment(d1 - d2, 2),
                    UxHwDoubleNthMoment(f1, 2), UxHwDoubleNthMoment(f2, 2), UxHwDoubleNthMoment(f1 - f2, 2));
        }
        uxHwSstaSparseFree(&max_sparse);
    }
    for (auto &domain : domains)
        uxHwSstaSparseFree(&domain.sparse);
    uxHwSstaSparseFree(&critical_sparse);
    if (sparse_state.failed)
        log_warning("SSTA: a sparse record allocation failed; the sparse results are incomplete.\n");
    log_info("SSTA: canonical record: mean=%.9f ns, std=%.9f ns, sensitivity=%.9f, residual=%.9f\n",
             critical_record.mean, std::sqrt(uxHwSstaCanonicalVariance(&critical_record, g_ssta_sources)),
             critical_record.sensitivity[0], critical_record.residual);

    static const char *const form_names[] = {"particle", "clark", "canonical", "propagate", "hybrid", "pure", "sparse"};
    log_info("SSTA: max form = %s\n", form_names[g_ssta_max_form]);
    log_info("SSTA: Critical path delay = %.3f ns\n", critical_delay);

    // Phase 7: Report distributional statistics
    //
    // [UxHw-SSTA Modification]
    //
    // On the SCCE, critical_delay is a distributional double. UxHwDoubleNthMoment
    // returns the mean (n=1) and the central second moment, the variance (n=2).
    // std = sqrt(variance). Do not subtract mean^2: NthMoment(x, 2) is already central.
    // 3σ point = mean + 3·std gives the 99.7% worst-case yield point.
    //
    // On native hardware (compat library), moments collapse to deterministic
    // values: mean = value, variance = 0. This is the correct degenerate case.
    //
    // Source: UxHw API https://docs.signaloid.io/docs/uxhw-api/
    {
        double delay_mean = UxHwDoubleNthMoment(critical_delay, 1);
        double delay_var = UxHwDoubleNthMoment(critical_delay, 2);
        double delay_std = (delay_var > 0.0) ? std::sqrt(delay_var) : 0.0;

        log_info("SSTA: Delay statistics: mean=%.3f ns, std=%.3f ns\n", delay_mean, delay_std);
        log_info("SSTA:   Delay at 3σ (99.7%% yield): %.3f ns\n", delay_mean + 3.0 * delay_std);

        // Fmax = 1000 / delay (ns → MHz). On the SCCE this is distributional.
        uncertain double fmax = 1000.0 / critical_delay;
        double fmax_mean = UxHwDoubleNthMoment(fmax, 1);
        double fmax_var = UxHwDoubleNthMoment(fmax, 2);
        double fmax_std = (fmax_var > 0.0) ? std::sqrt(fmax_var) : 0.0;

        log_info("SSTA: Fmax statistics: mean=%.2f MHz, std=%.2f MHz\n", fmax_mean, fmax_std);
        log_info("SSTA:   Fmax at 3σ (99.7%% yield): %.2f MHz\n", fmax_mean - 3.0 * fmax_std);
    }

    return critical_delay;
}

NEXTPNR_NAMESPACE_END

#endif // USE_UXHW

#endif // SSTA_PASS_H
