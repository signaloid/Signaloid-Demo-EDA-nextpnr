/*
 *	Copyright (c) 2026, Signaloid.
 *
 *	Permission is hereby granted, free of charge, to any person obtaining a copy
 *	of this software and associated documentation files (the "Software"), to deal
 *	in the Software without restriction, including without limitation the rights
 *	to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 *	copies of the Software, and to permit persons to whom the Software is
 *	furnished to do so, subject to the following conditions:
 *
 *	The above copyright notice and this permission notice shall be included in all
 *	copies or substantial portions of the Software.
 *
 *	THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 *	IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 *	FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 *	AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 *	LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 *	OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 *	SOFTWARE.
 */

/*
 *	[UxHw-SSTA Modification]
 *
 *	What:  Provides get_chipdb() for loading pre-built chipdb .bin files
 *	       from the filesystem, with support for split files.
 *
 *	Why:   Replaces nextpnr's embed.cc which requires either
 *	       boost::iostreams (for EXTERNAL_CHIPDB_ROOT) or CMake-generated
 *	       embedded data. This implementation uses only standard C++ I/O.
 *	       Split file support allows committing chipdb files that exceed
 *	       GitHub's 100MB limit (e.g. chipdb-5k.bin is 132MB, split into
 *	       two 66MB .partaa/.partab files).
 *
 *	How:   First tries to open <path> directly. If not found, looks for
 *	       split parts (<path>.partaa, <path>.partab, ...) and concatenates
 *	       them. Caches the result for the lifetime of the process.
 */

#include <cstdio>
#include <fstream>
#include <map>
#include <string>
#include <vector>

#include "embed.h"

NEXTPNR_NAMESPACE_BEGIN

#ifndef CHIPDB_ROOT
#error "CHIPDB_ROOT must be defined (path to directory containing chipdb .bin files)"
#endif

static bool read_file_into(const std::string &path, std::vector<char> &buf)
{
    std::ifstream f(path, std::ios::binary | std::ios::ate);
    if (!f)
        return false;

    std::streamsize size = f.tellg();
    f.seekg(0);

    size_t offset = buf.size();
    buf.resize(offset + size);
    f.read(buf.data() + offset, size);
    return true;
}

static bool read_split_parts(const std::string &base_path, std::vector<char> &buf)
{
    /*
     *	Split files use the suffix convention from the `split` command:
     *	.partaa, .partab, .partac, ...
     */
    buf.clear();
    bool found_any = false;

    for (char c1 = 'a'; c1 <= 'z'; c1++) {
        for (char c2 = 'a'; c2 <= 'z'; c2++) {
            std::string part_path = base_path + ".part";
            part_path += c1;
            part_path += c2;

            if (!read_file_into(part_path, buf)) {
                /* No more parts */
                return found_any;
            }
            found_any = true;
        }
    }
    return found_any;
}

const void *get_chipdb(const std::string &filename)
{
    static std::map<std::string, std::vector<char>> cache;

    if (!cache.count(filename)) {
        std::string base_path = std::string(CHIPDB_ROOT) + "/" + filename;
        auto &buf = cache[filename];

        /* Try reading the file directly first */
        if (read_file_into(base_path, buf)) {
            return buf.data();
        }

        /* Try reading split parts */
        if (read_split_parts(base_path, buf)) {
            fprintf(stderr, "Info: Loaded chipdb from split parts of %s (%zu bytes total)\n",
                    base_path.c_str(), buf.size());
            return buf.data();
        }

        fprintf(stderr, "Error: Cannot open chipdb file: %s (also tried split parts)\n",
                base_path.c_str());
        cache.erase(filename);
        return nullptr;
    }

    return cache.at(filename).data();
}

NEXTPNR_NAMESPACE_END
