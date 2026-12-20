#pragma once

#include <boost/multiprecision/cpp_int.hpp>

#include <cstdint>
#include <string>

namespace lotsolve::exact {

using boost::multiprecision::cpp_int;

// Exact base-10 value coefficient * 10**exponent, kept normalized by stripping
// trailing coefficient zeros (zero is always coefficient 0, exponent 0).
struct Decimal {
    cpp_int coefficient;
    int exponent = 0;
};

// Non-negative denominator rational used for precomputed per-share fee ratios.
struct Rational {
    cpp_int numerator;
    cpp_int denominator;
};

// Strict decimal literal parser: optional sign, decimal mantissa, optional
// scientific exponent.  Rejects whitespace, underscores, non-finite tokens and
// excessively large exponents/strings.
Decimal parse_decimal(const std::string& text, const std::string& name);
Decimal decimal_from_double_canonical(double value, const std::string& name);

bool is_zero(const Decimal& value);
bool is_negative(const Decimal& value);
int compare(const Decimal& left, const Decimal& right);
bool equal_value(const Decimal& left, const Decimal& right);

Decimal multiply(const Decimal& left, const Decimal& right);
Decimal multiply_by_integer(const Decimal& value, const cpp_int& factor);
Decimal add(const Decimal& left, const Decimal& right);

double to_double(const Decimal& value, const std::string& name);
Rational ratio(const Decimal& numerator, const Decimal& denominator);

}  // namespace lotsolve::exact
