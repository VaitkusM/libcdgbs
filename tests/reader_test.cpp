// Test of the file readers on files that are not what they should be.
//
// A reader must return false, with a message, for a file that is truncated,
// that has something else where a number is expected, or whose counts do
// not fit its contents -- and it must leave the SurfGBS object as it was.
// It must not crash, allocate without bound, or run without end: this test
// is registered with a time limit.
//
// A reader that fails in that way must not take the machine with it, so the
// test guards itself (see "The guard" below): it replaces the global
// allocation functions by ones that keep to a budget, and on POSIX systems
// it sets an alarm that ends the process.
//
// For every format a small valid file is written (a square of four cubic
// sides with two layers), and then
//   - cut before each of its values,
//   - given a word, "nan" or "inf" in the place of each of its values,
//   - given the particular faults listed in main().
// The example files are cut and damaged in the same way; of these only the
// first half is certain to be required, so the result is checked there, and
// elsewhere only that the reader returns.
//
// Run from the tests directory (the examples are read as ../examples/...).

#include "libcdgbs/SurfGBS.hpp"

#include <cctype>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <new>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#if defined(__unix__) || defined(__APPLE__)
#include <unistd.h>
#define READER_TEST_HAS_ALARM 1
#endif

// ---- The guard ----
//
// The whole test needs a few megabytes. A reader that sizes a container by
// a number it should have refused, or that grows one without end, is
// stopped here by std::bad_alloc long before the system runs short of
// memory: no allocation is granted that would bring the memory in use
// above the budget. (The allocation functions of a program may be replaced;
// the array, nothrow and sized forms of the library call these two.
// Over-aligned allocations are not counted.)

namespace guard {
const std::size_t kBudget = std::size_t(256) << 20; // bytes in use at one time
const std::size_t kHeader =
    alignof(std::max_align_t) > sizeof(std::size_t) ? alignof(std::max_align_t) : sizeof(std::size_t);
std::size_t in_use = 0; // the test has one thread
const unsigned kSeconds = 240; // for the whole test, which takes a few
}

void* operator new(std::size_t size) {
    if (size > guard::kBudget || guard::in_use > guard::kBudget - size) { throw std::bad_alloc(); }
    void* const block = std::malloc(size + guard::kHeader);
    if (!block) { throw std::bad_alloc(); }
    *static_cast<std::size_t*>(block) = size;
    guard::in_use += size;
    return static_cast<char*>(block) + guard::kHeader;
}

void operator delete(void* pointer) noexcept {
    if (!pointer) { return; }
    void* const block = static_cast<char*>(pointer) - guard::kHeader;
    guard::in_use -= *static_cast<std::size_t*>(block);
    std::free(block);
}

namespace {

using libcdgbs::SurfGBS;

int failures = 0;

void check(bool ok, const std::string& what) {
    if (!ok) {
        ++failures;
        std::cout << "FAILED: " << what << std::endl;
    }
}

typedef bool (SurfGBS::*Reader)(const std::string&, const SurfGBS::InputParams&);

struct Format {
    const char* name;
    Reader reader;
};

const Format kMGBS = {"mgbs", &SurfGBS::readMGBS};
const Format kGBS = {"gbs", &SurfGBS::readGBS};
const Format kNGBS = {"ngbs", &SurfGBS::readNGBS};
const Format kCGB = {"cgb", &SurfGBS::readCGB};
const Format kGBP = {"gbp", &SurfGBS::readGBP};
const Format kMLP = {"mlp", &SurfGBS::readMLP};

// ---- The valid files ----

// Control point `column` (0..3) of layer `layer` (0..1) of side `side` of
// the square [0, 3] x [0, 3].
std::string point(int side, int column, int layer) {
    const double corner[5][2] = {{0, 0}, {3, 0}, {3, 3}, {0, 3}, {0, 0}};
    const double inward[4][2] = {{0, 1}, {-1, 0}, {0, -1}, {1, 0}};
    const double t = column / 3.0;
    const double x = corner[side][0] + t * (corner[side + 1][0] - corner[side][0]) + layer * inward[side][0];
    const double y = corner[side][1] + t * (corner[side + 1][1] - corner[side][1]) + layer * inward[side][1];
    std::ostringstream text;
    text << x << " " << y << " " << 0.25 * layer;
    return text.str();
}

std::string layers(int side) {
    std::string text;
    for (int layer = 0; layer < 2; ++layer) {
        for (int column = 0; column < 4; ++column) { text += point(side, column, layer) + "\n"; }
    }
    return text;
}

const char* const kKnots = "0 0 0 0 1 1 1 1\n";

// A file: the part every value of which is required, and what may follow.
struct File {
    std::string required;
    std::string optional;
    size_t first = 0; // offset of the first value (after a comment line)
};

File mgbsFile() {
    File f;
    f.required = "1\n4\n";
    for (int side = 0; side < 4; ++side) { f.required += std::string("3 3 2 0\n") + kKnots + layers(side); }
    f.required += "100 50\n";
    return f;
}

File gbsFile() {
    File f;
    f.required = "1\n3\n0.0\n0.0\n4\n1.5 1.5 0\n";
    for (int side = 0; side < 4; ++side) { f.required += std::string("3 3 2\n") + kKnots + layers(side); }
    f.optional = "#\n1 1 1 1\n0 0 0 0\n0 0 1.0\n";
    return f;
}

File cgbFile() {
    File f;
    f.required = "1\n3\n0.0\n0.0\n4\n1.5 1.5 0\n";
    for (int side = 0; side < 4; ++side) { f.required += "3 2\n" + layers(side); }
    f.optional = "0\n1 1 1 1\n";
    return f;
}

File gbpFile() {
    // Degree 3: two layers; a side has the columns 0..2 on layer 0 and the
    // column 1 on layer 1.
    File f;
    f.required = "4 3\n1.5 1.5 0\n";
    for (int side = 0; side < 4; ++side) {
        for (int column = 0; column < 3; ++column) { f.required += point(side, column, 0) + "\n"; }
    }
    for (int side = 0; side < 4; ++side) { f.required += point(side, 1, 1) + "\n"; }
    return f;
}

File mlpFile() {
    File f;
    f.required = "1\n4\n";
    for (int side = 0; side < 4; ++side) {
        f.required += "4\n";
        for (int column = 0; column < 4; ++column) {
            f.required += "7 9 " + point(side, column, 0) + " " + point(side, column, 1) + "\n";
        }
    }
    return f;
}

File ngbsFile() {
    File f;
    f.required = "# a comment\n";
    f.first = f.required.size();
    f.required += "3\n75\n40\n1 30 2\n0\n3\n1\n4\n";
    for (int side = 0; side < 4; ++side) {
        f.required += std::string("3 3 2\n") + kKnots + "0 0\n" + layers(side);
        f.required += "1 1.0 3\n0.5 0.5 0.5\n";                // one ribbon control point
        f.required += std::string("3\n") + kKnots + "1 0 0\n1 0 0\n1 0 0\n1 0 0\n";
        f.required += "1\n0.5 0 0 1\n";                        // one control vector
    }
    return f;
}

// ---- Reading ----

std::string scratchPath(const std::string& extension) {
    return (std::filesystem::temp_directory_path() / ("libcdgbs_reader_test." + extension)).string();
}

// What a reader leaves in the object, as far as a later step would use it.
std::string state(const SurfGBS& surf) {
    std::ostringstream text;
    text.precision(17);
    text << surf.num_loops << " loops;";
    for (const auto& loop : surf.ribbons) {
        text << " " << loop.size() << " sides:";
        for (const auto& ribbon : loop) {
            const auto n = ribbon.numControlPoints();
            text << " " << ribbon.basisU().degree() << "/" << n[0] << "x" << n[1];
            for (size_t i = 0; i < n[0]; ++i) {
                for (size_t j = 0; j < n[1]; ++j) {
                    const auto p = ribbon.controlPoint(i, j);
                    text << " " << p[0] << " " << p[1] << " " << p[2];
                }
            }
        }
    }
    return text.str();
}

struct Result {
    bool ok = false;
    bool untouched = false; // the object was left as it was
    std::string messages;
    std::string state;
};

// Reads `text` as a file of the format. The messages of the library are
// collected instead of being printed.
Result read(const Format& format, const std::string& text) {
    const std::string path = scratchPath(format.name);
    {
        std::ofstream file(path, std::ios::binary);
        file << text;
    }
    SurfGBS surf;
    const std::string before = state(surf);
    SurfGBS::InputParams params;
    params.target_length = 0.5;
    params.merge_smooth_corners = false; // the ribbons as the reader made them
    std::ostringstream messages;
    std::streambuf* const previous = std::cerr.rdbuf(messages.rdbuf());
    Result result;
    try {
        result.ok = (surf.*format.reader)(path, params);
    }
    catch (const std::exception& e) {
        messages << "EXCEPTION: " << e.what();
        result.ok = false;
        result.untouched = false;
        std::cerr.rdbuf(previous);
        std::remove(path.c_str());
        result.messages = messages.str();
        result.state = "exception";
        return result;
    }
    std::cerr.rdbuf(previous);
    std::remove(path.c_str());
    result.messages = messages.str();
    result.state = state(surf);
    result.untouched = result.state == before;
    return result;
}

// A refused file: false, with an error message, nothing changed.
void checkRefused(const Format& format, const std::string& text, const std::string& what) {
    const Result r = read(format, text);
    const std::string label = std::string(format.name) + ": " + what;
    check(!r.ok, label + ": refused");
    check(r.untouched, label + ": the object is left as it was");
    check(r.messages.find("Error: ") != std::string::npos, label + ": an error message");
    check(r.messages.find("EXCEPTION") == std::string::npos, label + ": no exception");
}

void checkAccepted(const Format& format, const std::string& text, const std::string& what,
                   const std::string* same_as = nullptr) {
    const Result r = read(format, text);
    const std::string label = std::string(format.name) + ": " + what;
    check(r.ok, label + ": accepted" + (r.ok ? "" : " (" + r.messages + ")"));
    check(r.state.rfind("1 loops; 4 sides:", 0) == 0, label + ": one loop of four sides");
    if (same_as) { check(r.state == *same_as, label + ": the same ribbons"); }
}

// The values of `text` from `first` on: offset and length of each.
std::vector<std::pair<size_t, size_t> > values(const std::string& text, size_t first, size_t end) {
    std::vector<std::pair<size_t, size_t> > result;
    size_t i = first;
    while (i < end) {
        while (i < end && std::isspace(static_cast<unsigned char>(text[i]))) { ++i; }
        const size_t start = i;
        while (i < end && !std::isspace(static_cast<unsigned char>(text[i]))) { ++i; }
        if (i > start) { result.emplace_back(start, i - start); }
    }
    return result;
}

std::string replaced(const std::string& text, const std::pair<size_t, size_t>& value, const std::string& by) {
    return text.substr(0, value.first) + by + text.substr(value.first + value.second);
}

// `text` with its `occurrence`-th `from` replaced by `to` (the test fails
// if there is none: the valid files are fixed).
std::string edited(const std::string& text, const std::string& from, const std::string& to, int occurrence = 0) {
    size_t at = text.find(from);
    for (int k = 0; k < occurrence && at != std::string::npos; ++k) { at = text.find(from, at + 1); }
    if (at == std::string::npos) {
        check(false, "edit: '" + from + "' not found");
        return text;
    }
    return text.substr(0, at) + to + text.substr(at + from.size());
}

// Every cut and every damaged value of the required part is refused.
void checkEveryValue(const Format& format, const File& file) {
    const std::string whole = file.required + file.optional;
    const auto all = values(whole, file.first, file.required.size());
    check(all.size() > 20, std::string(format.name) + ": the valid file has values");
    for (size_t k = 0; k < all.size(); ++k) {
        const std::string at = "value " + std::to_string(k);
        checkRefused(format, whole.substr(0, all[k].first), "cut before " + at);
        for (const char* word : {"x", "nan", "inf"}) {
            checkRefused(format, replaced(whole, all[k], word), std::string("'") + word + "' as " + at);
        }
    }
}

// An example file, cut and damaged: the reader returns, a refused file
// changes nothing, and in the first half of the file every fault is one.
void checkExample(const Format& format, const std::string& name) {
    std::ifstream file("../examples/" + name);
    std::ostringstream content;
    content << file.rdbuf();
    const std::string text = content.str();
    const Result whole = read(format, text);
    check(whole.ok && !whole.untouched, name + ": read");
    const size_t first = std::string(format.name) == "ngbs" ? text.find('\n') + 1 : 0;
    const auto all = values(text, first, text.size());
    for (size_t k = 0; k < all.size(); k += 5) {
        const bool required = 2 * k < all.size();
        const std::string at = name + ", value " + std::to_string(k);
        for (int variant = 0; variant < 3; ++variant) {
            const std::string damaged = variant == 0   ? text.substr(0, all[k].first)
                                        : variant == 1 ? replaced(text, all[k], "x")
                                                       : replaced(text, all[k], "-999999999999");
            const Result r = read(format, damaged);
            const char* const kind = variant == 0 ? "cut" : variant == 1 ? "a word" : "a large negative number";
            check(r.messages.find("EXCEPTION") == std::string::npos, at + ", " + kind + ": no exception");
            check(r.ok || r.untouched, at + ", " + kind + ": a refused file changes nothing");
            if (required && variant < 2) { check(!r.ok, at + ", " + kind + ": refused"); }
        }
    }
}

}

int main() {
#ifdef READER_TEST_HAS_ALARM
    alarm(guard::kSeconds); // a reader that does not return: the process is ended
#endif
    // The guard is in force: a request above the budget is refused, and
    // what is requested and released is accounted for. (The allocation
    // functions are called by name: a compiler may remove a new-expression
    // whose result is not used.)
    {
        bool refused = false;
        try {
            void* const too_much = ::operator new(guard::kBudget + 1);
            ::operator delete(too_much);
        }
        catch (const std::bad_alloc&) {
            refused = true;
        }
        check(refused, "guard: an allocation above the budget is refused");
        const std::size_t before = guard::in_use;
        void* const block = ::operator new(1000);
        check(guard::in_use == before + 1000, "guard: an allocation is counted");
        ::operator delete(block);
        check(guard::in_use == before, "guard: a release is counted");
    }

    const std::pair<Format, File> formats[] = {
        {kMGBS, mgbsFile()}, {kGBS, gbsFile()}, {kNGBS, ngbsFile()},
        {kCGB, cgbFile()},   {kGBP, gbpFile()}, {kMLP, mlpFile()},
    };

    // The valid files are read, with and without what may follow them, and
    // whatever the line ends are.
    for (const auto& entry : formats) {
        const Format& format = entry.first;
        const File& file = entry.second;
        const Result r = read(format, file.required + file.optional);
        check(r.ok, std::string(format.name) + ": the valid file is read (" + r.messages + ")");
        checkAccepted(format, file.required + file.optional, "the valid file", &r.state);
        if (std::string(format.name) != "gbs") {
            // (The trailer of a .gbs file is tested below.)
            checkAccepted(format, file.required, "without the optional end", &r.state);
        }
        std::string windows;
        for (char c : file.required + file.optional) { windows += c == '\n' ? std::string("\r\n") : std::string(1, c); }
        checkAccepted(format, windows, "with CR LF line ends", &r.state);
        std::string no_end = file.required + file.optional;
        while (!no_end.empty() && no_end.back() == '\n') { no_end.pop_back(); }
        checkAccepted(format, no_end, "without a final line end", &r.state);
        checkAccepted(format, file.required + file.optional + "\n\n  \n", "with blank lines at the end", &r.state);
    }

    // Files that are not there, or hold nothing.
    for (const auto& entry : formats) {
        const Format& format = entry.first;
        checkRefused(format, "", "an empty file");
        checkRefused(format, " \n\t\n\n", "a blank file");
        checkRefused(format, "This is not a patch file.\nNot at all.\n", "a text file");
        checkRefused(format, std::string(64, '\0'), "a file of zero bytes");
        {
            SurfGBS surf;
            std::ostringstream messages;
            std::streambuf* const previous = std::cerr.rdbuf(messages.rdbuf());
            const bool missing = (surf.*format.reader)(scratchPath("missing") + "/no/such/file", SurfGBS::InputParams());
            const bool directory = (surf.*format.reader)(std::filesystem::temp_directory_path().string(),
                                                         SurfGBS::InputParams());
            std::cerr.rdbuf(previous);
            check(!missing, std::string(format.name) + ": a missing file is refused");
            check(!directory, std::string(format.name) + ": a directory is refused");
            check(surf.ribbons.empty(), std::string(format.name) + ": nothing is read from them");
        }
    }

    // Cut anywhere, or with something else in the place of a value.
    for (const auto& entry : formats) { checkEveryValue(entry.first, entry.second); }

    // Counts that cannot be.
    const std::string huge = "999999999999";
    {
        const std::string text = formats[0].second.required; // mgbs
        checkRefused(kMGBS, edited(text, "1\n", "0\n"), "no loops");
        checkRefused(kMGBS, edited(text, "1\n", "-1\n"), "a negative number of loops");
        checkRefused(kMGBS, edited(text, "1\n", huge + "\n"), "a huge number of loops");
        checkRefused(kMGBS, edited(text, "\n4\n", "\n0\n"), "no sides");
        checkRefused(kMGBS, edited(text, "\n4\n", "\n-4\n"), "a negative number of sides");
        checkRefused(kMGBS, edited(text, "\n4\n", "\n" + huge + "\n"), "a huge number of sides");
        checkRefused(kMGBS, edited(text, "\n4\n", "\n5\n"), "more sides than there are");
        checkRefused(kMGBS, edited(text, "3 3 2 0", "3 0 2 0"), "the s-degree 0");
        checkRefused(kMGBS, edited(text, "3 3 2 0", "3 -3 2 0"), "a negative s-degree");
        checkRefused(kMGBS, edited(text, "3 3 2 0", "3 3 0 0"), "no layers");
        checkRefused(kMGBS, edited(text, "3 3 2 0", "3 3 -2 0"), "a negative number of layers");
        checkRefused(kMGBS, edited(text, "3 3 2 0", "3 3 " + huge + " 0"), "a huge number of layers");
        checkRefused(kMGBS, edited(text, "3 3 2 0", "3 3 3 0", 3), "more layers than there are");
        checkRefused(kMGBS, edited(text, "3 3 2 0", "101 3 2 0"), "the h-degree 101");
        checkRefused(kMGBS, edited(text, "3 3 2 0", huge + " 3 2 0"), "a huge h-degree");
        checkRefused(kMGBS, edited(text, "3 3 2 0", "3 3 2"), "a side header of three numbers");
        checkRefused(kMGBS, edited(text, "3 3 2 0", "3 4 2 0"), "a degree the knots do not fit");
        checkRefused(kMGBS, edited(text, kKnots, "0 0 0 0 1 1 1\n"), "a knot too few");
        checkRefused(kMGBS, edited(text, kKnots, "0 0 0 0 1 1 1 1 1\n", 3), "a knot too many");
        checkRefused(kMGBS, edited(text, kKnots, "0 0 0 0 1 1 0.5 1\n"), "knots that decrease");
        checkRefused(kMGBS, edited(text, kKnots, "0 0 0 0 0 0 0 0\n"), "knots that are all equal");
        checkRefused(kMGBS, edited(text, kKnots, "0 0 0 0 1 1 1 1 # knots\n"), "words on the knot line");
        checkRefused(kMGBS, edited(text, kKnots, "\n"), "an empty knot line");
        checkRefused(kMGBS, edited(text, kKnots, "0 0.25 0.5 0.75 1\n"), "unclamped knots on the perimeter");
        checkRefused(kMGBS, edited(text, "100 50\n", ""), "no resolutions");
        checkRefused(kMGBS, edited(text, "100 50\n", "100\n"), "one resolution");
        // Values that are allowed: no h-degree given, or the largest one.
        checkAccepted(kMGBS, edited(text, "3 3 2 0", "0 3 2 0"), "the h-degree 0");
        checkAccepted(kMGBS, edited(text, "3 3 2 0", "-1 3 2 0"), "a negative h-degree (none)");
        checkAccepted(kMGBS, edited(text, "3 3 2 0", "100 3 2 0"), "the h-degree 100");
        checkAccepted(kMGBS, edited(text, "100 50\n", "100 50 10\n"), "a third number at the end");
        checkAccepted(kMGBS, edited(text, kKnots, "0 0 0 0 2.5 2.5 2.5 2.5\n"), "knots on another interval");
    }
    {
        const File& file = formats[1].second; // gbs
        const std::string text = file.required;
        checkRefused(kGBS, edited(text, "\n4\n", "\n0\n"), "no sides");
        checkRefused(kGBS, edited(text, "\n4\n", "\n" + huge + "\n"), "a huge number of sides");
        checkRefused(kGBS, edited(text, "3 3 2\n", "0 3 2\n"), "the s-degree 0");
        checkRefused(kGBS, edited(text, "3 3 2\n", "3 3 0\n"), "no layers");
        checkRefused(kGBS, edited(text, "3 3 2\n", "3 3 " + huge + "\n"), "a huge number of layers");
        checkRefused(kGBS, edited(text, "3 3 2\n", "3 101 2\n"), "the h-degree 101");
        checkRefused(kGBS, edited(text, kKnots, "0 0 0 0 1 1 1\n"), "a knot too few");
        checkRefused(kGBS, edited(text, kKnots, "0 0 1 0 1 1 1 1\n"), "knots that decrease");
        checkRefused(kGBS, edited(text, kKnots, "1 1 1 1 1 1 1 1\n"), "knots that are all equal");
        // The trailer is optional, and one that is not complete is ignored.
        const Result plain = read(kGBS, text);
        check(plain.ok, "gbs: without a trailer");
        const Result complete = read(kGBS, text + file.optional);
        check(complete.ok && complete.state == plain.state, "gbs: a trailer without flags changes nothing");
        const Result partial = read(kGBS, text + "#\n1 1 1 1\n1 1\n");
        check(partial.ok && partial.state == plain.state, "gbs: an incomplete trailer is ignored");
        const Result flagged = read(kGBS, text + "#\n1 1 1 1\n1 1 1 1\n0 0 1.0\n");
        check(flagged.ok && flagged.state != plain.state, "gbs: flagged sides lose their last layer");
        checkAccepted(kGBS, edited(text, "3 3 2\n", "3 0 2\n"), "the h-degree 0");
    }
    {
        const std::string text = formats[2].second.required; // ngbs
        checkRefused(kNGBS, edited(text, "1\n4\n", "0\n4\n"), "no loops");
        checkRefused(kNGBS, edited(text, "1\n4\n", huge + "\n4\n"), "a huge number of loops");
        checkRefused(kNGBS, edited(text, "1\n4\n", "1\n0\n"), "no sides");
        checkRefused(kNGBS, edited(text, "1\n4\n", "1\n" + huge + "\n"), "a huge number of sides");
        checkRefused(kNGBS, edited(text, "3 3 2\n", "0 3 2\n"), "the s-degree 0");
        checkRefused(kNGBS, edited(text, "3 3 2\n", "3 3 0\n"), "no layers");
        checkRefused(kNGBS, edited(text, "3 3 2\n", "3 3 " + huge + "\n"), "a huge number of layers");
        checkRefused(kNGBS, edited(text, kKnots, "0 0 0 0 1 1 1\n"), "a knot too few");
        checkRefused(kNGBS, edited(text, "1 1.0 3\n", huge + " 1.0 3\n"), "a huge number of ribbon control points");
        checkRefused(kNGBS, edited(text, "1 1.0 3\n", "2 1.0 3\n"), "more ribbon control points than there are");
        checkRefused(kNGBS, edited(text, std::string("3\n") + kKnots + "1 0 0", std::string("-1\n") + kKnots + "1 0 0"),
                     "a negative degree of the alpha/beta functions");
        checkRefused(kNGBS, edited(text, std::string("3\n") + kKnots + "1 0 0", std::string("9\n") + kKnots + "1 0 0"),
                     "a degree the alpha/beta knots do not fit");
        checkRefused(kNGBS, edited(text, "1\n0.5 0 0 1\n", huge + "\n0.5 0 0 1\n", 3), "a huge number of control vectors");
        checkRefused(kNGBS, edited(text, "1\n0.5 0 0 1\n", "2\n0.5 0 0 1\n", 3), "more control vectors than there are");
        checkAccepted(kNGBS, edited(text, "1 1.0 3\n0.5 0.5 0.5\n", "0 1.0 3\n"), "no ribbon control points");
        checkAccepted(kNGBS, edited(text, "1\n0.5 0 0 1\n", "0\n"), "no control vectors");
        checkAccepted(kNGBS, text + "1.0 2.0 3.0\n4.0 5.0 6.0\n", "with interior control points after the sides");
    }
    {
        const std::string text = formats[3].second.required; // cgb
        checkRefused(kCGB, edited(text, "\n4\n", "\n0\n"), "no sides");
        checkRefused(kCGB, edited(text, "\n4\n", "\n" + huge + "\n"), "a huge number of sides");
        checkRefused(kCGB, edited(text, "\n3 2\n", "\n0 2\n"), "the degree 0");
        checkRefused(kCGB, edited(text, "\n3 2\n", "\n" + huge + " 2\n"), "a huge degree");
        checkRefused(kCGB, edited(text, "\n3 2\n", "\n3 0\n"), "no layers");
        checkRefused(kCGB, edited(text, "\n3 2\n", "\n3 " + huge + "\n"), "a huge number of layers");
        checkRefused(kCGB, edited(text, "\n3 2\n", "\n1000000 1000000\n"), "a degree and layers whose product is huge");
        checkRefused(kCGB, edited(text, "\n3 2\n", "\n4 2\n", 3), "a degree with more points than there are");
    }
    {
        const std::string text = formats[4].second.required; // gbp
        checkRefused(kGBP, edited(text, "4 3\n", "0 3\n"), "no sides");
        checkRefused(kGBP, edited(text, "4 3\n", "-4 3\n"), "a negative number of sides");
        checkRefused(kGBP, edited(text, "4 3\n", huge + " 3\n"), "a huge number of sides");
        checkRefused(kGBP, edited(text, "4 3\n", "4 0\n"), "the degree 0");
        checkRefused(kGBP, edited(text, "4 3\n", "4 " + huge + "\n"), "a huge degree");
        checkRefused(kGBP, edited(text, "4 3\n", "1000000 1000000\n"), "sides and a degree whose product is huge");
        checkRefused(kGBP, edited(text, "4 3\n", "4 5\n"), "a degree with more points than there are");
        checkRefused(kGBP, edited(text, "4 3\n", "5 3\n"), "more sides than there are");
    }
    {
        const std::string text = formats[5].second.required; // mlp
        checkRefused(kMLP, edited(text, "1\n4\n", "0\n4\n"), "no loops");
        checkRefused(kMLP, edited(text, "1\n4\n", "-1\n4\n"), "a negative number of loops");
        checkRefused(kMLP, edited(text, "1\n4\n", huge + "\n4\n"), "a huge number of loops");
        checkRefused(kMLP, edited(text, "1\n4\n", "1\n0\n"), "no sides");
        checkRefused(kMLP, edited(text, "1\n4\n", "1\n" + huge + "\n"), "a huge number of sides");
        checkRefused(kMLP, edited(text, "\n4\n7", "\n0\n7"), "a side without control points");
        checkRefused(kMLP, edited(text, "\n4\n7", "\n1\n7"), "a side with one control point");
        checkRefused(kMLP, edited(text, "\n4\n7", "\n" + huge + "\n7"), "a side with a huge number of control points");
        checkRefused(kMLP, edited(text, "\n4\n7", "\n5\n7", 3), "a side with more control points than there are");
    }

    // A reader that refuses a file leaves an object that was in use alone.
    for (const auto& entry : formats) {
        const Format& format = entry.first;
        const std::string path = scratchPath(format.name);
        SurfGBS surf;
        SurfGBS::InputParams params;
        params.target_length = 0.5;
        {
            std::ofstream file(path, std::ios::binary);
            file << entry.second.required + entry.second.optional;
        }
        check((surf.*format.reader)(path, params), std::string(format.name) + ": read before a refused file");
        const std::string before = state(surf);
        {
            std::ofstream file(path, std::ios::binary);
            file << entry.second.required.substr(0, entry.second.required.size() / 2);
        }
        std::ostringstream messages;
        std::streambuf* const previous = std::cerr.rdbuf(messages.rdbuf());
        const bool again = (surf.*format.reader)(path, params);
        std::cerr.rdbuf(previous);
        std::remove(path.c_str());
        check(!again, std::string(format.name) + ": half a file is refused");
        check(state(surf) == before, std::string(format.name) + ": the ribbons read before are kept");
    }

    // The messages name the file, its format and the line.
    {
        const Result r = read(kMGBS, edited(formats[0].second.required, "3 3 2 0", "3 3 two 0"));
        check(r.messages.find("libcdgbs_reader_test.mgbs") != std::string::npos, "message: the file");
        check(r.messages.find("(mgbs)") != std::string::npos, "message: the format");
        check(r.messages.find("line 3: the number of layers of a side is expected") != std::string::npos,
              "message: line and value (" + r.messages + ")");
        const Result cut = read(kCGB, "1\n3\n0.0\n0.0\n4\n");
        check(cut.messages.find("the file ends where the central control point is expected") != std::string::npos,
              "message: the end of the file (" + cut.messages + ")");
        const Result knots = read(kGBS, edited(formats[1].second.required, kKnots, "0 0 0 0 1 1 0.5 1\n"));
        check(knots.messages.find("line 8: the knot vector decreases") != std::string::npos,
              "message: the knot line (" + knots.messages + ")");
    }

    // The example files, cut and damaged.
    checkExample(kMGBS, "VShape_hole.mgbs");
    checkExample(kMGBS, "patch-1.mgbs");
    checkExample(kMGBS, "pd-pocket.mgbs");
    checkExample(kMGBS, "H1_CBP_MLP71.mgbs");
    checkExample(kMGBS, "Palack_V3.mgbs");
    checkExample(kGBS, "DoubleVB.gbs");
    checkExample(kNGBS, "VShape.ngbs");
    checkExample(kCGB, "Pocket.cgb");
    checkExample(kGBP, "Pocket6.gbp");
    checkExample(kMLP, "threeloops.mlp");

    if (failures == 0) {
        std::cout << "reader_test: all checks passed" << std::endl;
        return 0;
    }
    std::cout << "reader_test: " << failures << " check(s) failed" << std::endl;
    return 1;
}
