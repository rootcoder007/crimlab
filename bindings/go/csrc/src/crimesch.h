// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The eleven columns of an open incident table, put into the one order and
// the one type every model in the package reads (crimesch()), shared by the
// R binding (bcrimesch.cpp) and clab_jrun() (cli/jcrimesch.inc). Nothing here
// knows about R or JSON.
//
// A table arrives as the columns it carries: each row of each column a
// number, a piece of text or nothing at all. It leaves as the twelve columns
// of the internal form in one fixed order - the identifier, the date, the
// three counts of the calendar, the four descriptors of the offence, the two
// coordinates and the geometry that ptwkt() makes of them. The date is a day
// number, the days since 1970-01-01 that R's Date holds, so that two bindings
// need not agree on a calendar to agree on a date; it is date_single where
// that column gives one and otherwise the date year, month and day name
// together, and a row with neither is missing rather than a guess at the
// year's first of January.
#ifndef CLAB_CRIMESCH_H
#define CLAB_CRIMESCH_H

#include <cstddef>
#include <string>
#include <vector>

namespace crimesch {

// The eleven columns the table must carry, in the order the internal form
// gives the first eleven of its twelve.
extern const char *const need[11];

// One column of a table: for each row the number it holds in x (a value that
// is not a number, and a row that holds nothing, are NaN), the text it holds
// in s, and in m whether it holds nothing at all. A binding fills what it
// has: a column of text sets s, a column of numbers sets x, and a binding
// that can write both for every row (as R's as.character() does) lets one
// column be read as either.
struct Col {
  std::string nm;
  std::vector<double> x;
  std::vector<std::string> s;
  std::vector<char> m;
  std::size_t n() const { return m.size(); }
};

// check(): the eleven columns are there, each holding what its name says.
// Every absent column is named at once, before anything is converted, and a
// column that is not what it claims - a year of "soon", a longitude of
// "north" - is refused by name.
bool check(const std::vector<Col> &c, std::string &err);

// The internal form: n rows of the twelve columns, in the order the R help
// page gives them. A text column holds "" where the row holds nothing, a
// column of numbers NaN.
struct Frame {
  std::size_t n = 0;
  std::vector<Col> col;  // the twelve, in order, named
  // true for the column that holds text: uid, the four descriptors, geometry
  static bool istext(std::size_t j) {
    return j == 0 || (j >= 5 && j <= 8) || j == 11;
  }
};

// build(): the internal form of the table whose columns are c. Columns
// beyond the eleven are ignored, the caller carrying them through unchanged.
bool build(const std::vector<Col> &c, Frame &f, std::string &err);

// The day number of a civil date in the proleptic Gregorian calendar, as
// R's Date counts the days from 1970-01-01. False when year, month and day
// name no date: a month outside 1 to 12, or a day outside the month.
bool gday(int y, int m, int d, double &o);

}  // namespace crimesch

#endif
