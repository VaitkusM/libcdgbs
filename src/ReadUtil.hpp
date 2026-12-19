#pragma once
// Input of the file readers (Read*.cpp).
//
// A reader parses the whole file into local data, checking every value it
// takes, and hands the ribbons to load_ribbons only when the file has been
// read to the end. A file that is truncated, contains something that is
// not a number where one is expected, or declares counts that do not fit
// its contents is reported on std::cerr with its line, and the reader
// returns false without having changed the SurfGBS object.
//
// The numbers are extracted with the stream operators of the standard
// library, as the readers always did, so a valid file gives the same
// values as before.
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>

#include <geometry.hh>

namespace libcdgbs {
namespace read_util {

  /// The largest cross-degree (h-degree) taken from a file. The degree is
  /// only a number in the header of a side, so nothing else in the file
  /// bounds it; the blend functions are Bernstein polynomials of this
  /// degree. Far above the degrees in use (3 to 7).
  constexpr long long max_cross_degree = 100;

  class Input {
  public:
    /// Reads the file into memory. `format` names it in the messages.
    Input(const std::string& filename, const char* format) : filename_(filename), format_(format) {
      std::ifstream file(filename);
      if (!file) {
        std::cerr << "Error: cannot open " << filename << std::endl;
        return;
      }
      std::ostringstream content;
      content << file.rdbuf();
      text_ = content.str();
      stream_.str(text_);
      opened_ = true;
    }

    bool opened() const { return opened_; }

    /// No more numbers than this can stand in the file (a number and its
    /// separator take two characters). Every count that sizes an
    /// allocation is checked against it, so a damaged count cannot make a
    /// reader allocate more than a small multiple of the file size.
    long long capacity() const { return static_cast<long long>(text_.size() / 2) + 1; }

    /// Reports that the file does not continue as it should: `what` is
    /// expected at the current position. Returns false.
    bool expected(const std::string& what) {
      const size_t offset = position();
      if (text_.find_first_not_of(" \t\r\n", offset) == std::string::npos) {
        return report("the file ends where " + what + " is expected");
      }
      return report("line " + std::to_string(lineOf(offset)) + ": " + what + " is expected");
    }

    /// Reports a problem with the value read last. Returns false.
    bool fail(const std::string& message) {
      return report("line " + std::to_string(lineOf(position())) + ": " + message);
    }

    /// Reports a problem with the line read last by line(). Returns false.
    bool failLine(const std::string& message) {
      return report("line " + std::to_string(lastLine_) + ": " + message);
    }

    /// An integer in [min, max].
    bool integer(long long& value, long long min, long long max, const char* what) {
      long long v = 0;
      if (!(stream_ >> v)) { return expected(what); }
      if (v < min || v > max) {
        std::ostringstream text;
        text << what << " is " << v << "; it must be ";
        if (max == std::numeric_limits<long long>::max()) { text << "at least " << min; }
        else { text << "from " << min << " to " << max; }
        return fail(text.str());
      }
      value = v;
      return true;
    }

    /// An integer of any value that fits an int.
    bool integer(int& value, const char* what) {
      long long v = 0;
      if (!integer(v, std::numeric_limits<int>::min(), std::numeric_limits<int>::max(), what)) { return false; }
      value = static_cast<int>(v);
      return true;
    }

    /// A count: an integer from `min` up to what the file can hold.
    bool count(size_t& value, long long min, const char* what) {
      long long v = 0;
      if (!(stream_ >> v)) { return expected(what); }
      if (v < min || v > capacity()) {
        std::ostringstream text;
        text << what << " is " << v;
        if (v < min) { text << "; it must be at least " << min; }
        else { text << ", more than the file can hold"; }
        return fail(text.str());
      }
      value = static_cast<size_t>(v);
      return true;
    }

    /// A finite number.
    bool number(double& value, const char* what) {
      double v = 0.0;
      if (!(stream_ >> v)) { return expected(what); }
      if (!std::isfinite(v)) { return fail(std::string(what) + " is not a finite number"); }
      value = v;
      return true;
    }

    /// Three finite numbers.
    bool point(Geometry::Point3D& p, const char* what) {
      double x = 0.0, y = 0.0, z = 0.0;
      if (!number(x, what) || !number(y, what) || !number(z, what)) { return false; }
      p = {x, y, z};
      return true;
    }

    /// True if rows x columns points can stand in the file.
    bool holds(size_t rows, size_t columns) const {
      const size_t points = static_cast<size_t>(capacity()) / 3 + 1;
      return rows == 0 || columns <= points / rows;
    }

    /// `rows` layers of `columns` control points, layer by layer; stored
    /// with the columns outermost (ctrl[column * rows + row]), as the
    /// ribbon surfaces take them.
    bool grid(Geometry::PointVector& ctrl, size_t rows, size_t columns) {
      if (!holds(rows, columns)) {
        std::ostringstream text;
        text << rows << " layers of " << columns << " control points are more than the file can hold";
        return fail(text.str());
      }
      ctrl.assign(rows * columns, Geometry::Point3D());
      for (size_t i = 0; i < rows; ++i) {
        for (size_t j = 0; j < columns; ++j) {
          if (!point(ctrl[j * rows + i], "a control point")) { return false; }
        }
      }
      return true;
    }

    /// The numbers of the line after the current one (a knot vector has no
    /// count: it is its line). The rest of the current line is skipped.
    bool line(Geometry::DoubleVector& values, const char* what) {
      values.clear();
      stream_.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
      lastLine_ = lineOf(position());
      std::string text;
      if (!std::getline(stream_, text)) {
        return report(std::string("the file ends where ") + what + " is expected");
      }
      std::istringstream tokens(text);
      std::string token;
      while (tokens >> token) {
        std::istringstream item(token);
        double v = 0.0;
        if (!(item >> v) || !std::isfinite(v) || item.peek() != std::char_traits<char>::eof()) {
          return failLine("'" + token + "' in " + what + " is not a number");
        }
        values.push_back(v);
      }
      return true;
    }

    /// Skips the rest of the current line; `what` is the line expected.
    bool skipLine(const char* what) {
      std::string text;
      if (!std::getline(stream_, text)) { return expected(what); }
      return true;
    }

    /// For the optional parts of a format, which are read leniently.
    std::istream& stream() { return stream_; }

  private:
    // The offset of the next character to read (the end of the file after
    // a failed extraction that reached it).
    size_t position() {
      stream_.clear();
      const std::streamoff pos = stream_.tellg();
      return pos < 0 ? text_.size() : std::min(text_.size(), static_cast<size_t>(pos));
    }

    // The line of the character at `offset`, counted from 1. The count
    // continues from the offset asked for last (the knot lines of a large
    // file would otherwise each cost a pass over it).
    size_t lineOf(size_t offset) {
      offset = std::min(offset, text_.size());
      if (offset < countedTo_) {
        countedTo_ = 0;
        countedLine_ = 1;
      }
      for (; countedTo_ < offset; ++countedTo_) {
        if (text_[countedTo_] == '\n') { ++countedLine_; }
      }
      return countedLine_;
    }

    bool report(const std::string& message) {
      std::cerr << "Error: " << filename_ << " (" << format_ << "): " << message << std::endl;
      stream_.setstate(std::ios::failbit);
      return false;
    }

    std::string filename_;
    const char* format_;
    std::string text_;
    std::istringstream stream_;
    bool opened_ = false;
    size_t lastLine_ = 1; // the line read last by line()
    size_t countedTo_ = 0, countedLine_ = 1; // lineOf: the line of this offset
  };

  /// Checks the knots of a side of degree `degree` and gives the number of
  /// its control columns: at least 2 (degree + 1) knots that do not
  /// decrease and span a parameter interval of positive length.
  inline bool sideKnots(Input& in, const Geometry::DoubleVector& knots, size_t degree, size_t& columns,
                        const char* what = "the knot vector") {
    std::ostringstream text;
    if (knots.size() < 2 * (degree + 1)) {
      text << what << " of a side of degree " << degree << " needs at least " << 2 * (degree + 1)
           << " knots; the line has " << knots.size();
      return in.failLine(text.str());
    }
    for (size_t k = 0; k + 1 < knots.size(); ++k) {
      if (knots[k] > knots[k + 1]) {
        text << what << " decreases (" << knots[k] << " is followed by " << knots[k + 1] << ")";
        return in.failLine(text.str());
      }
    }
    columns = knots.size() - degree - 1;
    if (!(knots[degree] < knots[columns])) {
      text << what << " spans no parameter interval";
      return in.failLine(text.str());
    }
    return true;
  }

  /// The knots of a Bezier side of this degree.
  inline Geometry::DoubleVector bezierKnots(size_t degree) {
    Geometry::DoubleVector knots;
    knots.insert(knots.end(), degree + 1, 0.0);
    knots.insert(knots.end(), degree + 1, 1.0);
    return knots;
  }

}
}
