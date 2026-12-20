#include "exact.hpp"

#include <boost/multiprecision/cpp_dec_float.hpp>

#include <algorithm>
#include <cctype>
#include <charconv>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace lotsolve::exact {
namespace {

constexpr int kMaxDecimalExponent = 20000;
constexpr std::size_t kMaxDecimalTextLength = 4096;

cpp_int pow10(int exponent) {
    if (exponent < 0) {
        throw std::invalid_argument("negative power of ten in exact decimal");
    }
    cpp_int result = 1;
    cpp_int base = 10;
    int remaining = exponent;
    while (remaining > 0) {
        if ((remaining & 1) != 0) {
            result *= base;
        }
        remaining >>= 1;
        if (remaining > 0) {
            base *= base;
        }
    }
    return result;
}

cpp_int abs_cpp_int(const cpp_int& value) {
    return value < 0 ? -value : value;
}

cpp_int gcd_cpp_int(cpp_int left, cpp_int right) {
    left = abs_cpp_int(left);
    right = abs_cpp_int(right);
    while (right != 0) {
        cpp_int remainder = left % right;
        left = right;
        right = remainder;
    }
    return left;
}

void check_exponent(int exponent, const std::string& name) {
    if (exponent < -kMaxDecimalExponent || exponent > kMaxDecimalExponent) {
        throw std::invalid_argument(
            name + " decimal exponent is outside the supported range");
    }
}

void normalize(Decimal& value) {
    if (value.coefficient == 0) {
        value.exponent = 0;
        return;
    }
    const bool negative = value.coefficient < 0;
    cpp_int magnitude = negative ? -value.coefficient : value.coefficient;
    int exponent = value.exponent;
    while (magnitude % 10 == 0) {
        magnitude /= 10;
        ++exponent;
        check_exponent(exponent, "normalized");
    }
    value.coefficient = negative ? -magnitude : magnitude;
    value.exponent = exponent;
}

}  // namespace

Decimal parse_decimal(const std::string& text, const std::string& name) {
    if (text.empty()) {
        throw std::invalid_argument(name + " must be a non-empty decimal string");
    }
    if (text.size() > kMaxDecimalTextLength) {
        throw std::invalid_argument(name + " decimal string is too long");
    }
    std::size_t index = 0;
    bool negative = false;
    if (text[index] == '+' || text[index] == '-') {
        negative = text[index] == '-';
        ++index;
        if (index == text.size()) {
            throw std::invalid_argument(name + " is not a valid decimal string");
        }
    }
    std::string digits;
    digits.reserve(text.size());
    std::size_t fractional_digits = 0;
    bool saw_digit = false;
    bool saw_dot = false;
    while (index < text.size()) {
        const unsigned char character = static_cast<unsigned char>(text[index]);
        if (character >= '0' && character <= '9') {
            digits.push_back(static_cast<char>(character));
            saw_digit = true;
            if (saw_dot) {
                ++fractional_digits;
            }
            ++index;
        } else if (character == '.' && !saw_dot) {
            if (!saw_digit) {
                throw std::invalid_argument(name + " is not a valid decimal string");
            }
            saw_dot = true;
            ++index;
            if (index == text.size() ||
                !(text[index] >= '0' && text[index] <= '9')) {
                throw std::invalid_argument(name + " is not a valid decimal string");
            }
        } else {
            break;
        }
    }
    if (!saw_digit) {
        throw std::invalid_argument(name + " is not a valid decimal string");
    }
    long long explicit_exponent = 0;
    if (index < text.size() && (text[index] == 'e' || text[index] == 'E')) {
        ++index;
        bool exponent_negative = false;
        if (index < text.size() && (text[index] == '+' || text[index] == '-')) {
            exponent_negative = text[index] == '-';
            ++index;
        }
        if (index == text.size()) {
            throw std::invalid_argument(name + " is not a valid decimal string");
        }
        long long magnitude = 0;
        while (index < text.size()) {
            const unsigned char character =
                static_cast<unsigned char>(text[index]);
            if (character < '0' || character > '9') {
                break;
            }
            magnitude = magnitude * 10 + (character - '0');
            if (magnitude > kMaxDecimalExponent + 500) {
                throw std::invalid_argument(
                    name + " decimal exponent is outside the supported range");
            }
            ++index;
        }
        explicit_exponent = exponent_negative ? -magnitude : magnitude;
    }
    if (index != text.size()) {
        throw std::invalid_argument(name + " is not a valid decimal string");
    }

    std::size_t first_nonzero = 0;
    while (first_nonzero < digits.size() && digits[first_nonzero] == '0') {
        ++first_nonzero;
    }
    Decimal result;
    if (first_nonzero == digits.size()) {
        result.coefficient = 0;
        result.exponent = 0;
        return result;
    }
    cpp_int coefficient = 0;
    for (std::size_t position = first_nonzero; position < digits.size();
         ++position) {
        coefficient *= 10;
        coefficient += digits[position] - '0';
    }
    if (negative) {
        coefficient = -coefficient;
    }
    const long long exponent_ll =
        explicit_exponent - static_cast<long long>(fractional_digits);
    check_exponent(static_cast<int>(exponent_ll), name);
    result.coefficient = coefficient;
    result.exponent = static_cast<int>(exponent_ll);
    normalize(result);
    return result;
}

Decimal decimal_from_double_canonical(double value, const std::string& name) {
    if (!std::isfinite(value)) {
        throw std::invalid_argument(name + " must be finite");
    }
    if (value == 0.0) {
        return Decimal{cpp_int{0}, 0};
    }
    char buffer[128];
    const auto result = std::to_chars(
        buffer, buffer + sizeof(buffer), value, std::chars_format::general);
    if (result.ec != std::errc()) {
        throw std::invalid_argument(
            name + " could not be converted to canonical decimal");
    }
    return parse_decimal(
        std::string(buffer, static_cast<std::size_t>(result.ptr - buffer)),
        name);
}

bool is_zero(const Decimal& value) { return value.coefficient == 0; }

bool is_negative(const Decimal& value) { return value.coefficient < 0; }

int compare(const Decimal& left, const Decimal& right) {
    const int left_sign =
        left.coefficient == 0 ? 0 : (left.coefficient < 0 ? -1 : 1);
    const int right_sign =
        right.coefficient == 0 ? 0 : (right.coefficient < 0 ? -1 : 1);
    if (left_sign != right_sign) {
        return left_sign < right_sign ? -1 : 1;
    }
    if (left_sign == 0) {
        return 0;
    }
    const int common_exponent = std::min(left.exponent, right.exponent);
    const int left_shift = left.exponent - common_exponent;
    const int right_shift = right.exponent - common_exponent;
    if (left_shift > kMaxDecimalExponent || right_shift > kMaxDecimalExponent) {
        throw std::invalid_argument("decimal comparison exponent span is too large");
    }
    const cpp_int left_magnitude =
        abs_cpp_int(left.coefficient) * pow10(left_shift);
    const cpp_int right_magnitude =
        abs_cpp_int(right.coefficient) * pow10(right_shift);
    int magnitude_compare = 0;
    if (left_magnitude < right_magnitude) {
        magnitude_compare = -1;
    } else if (left_magnitude > right_magnitude) {
        magnitude_compare = 1;
    }
    return left_sign > 0 ? magnitude_compare : -magnitude_compare;
}

bool equal_value(const Decimal& left, const Decimal& right) {
    return left.coefficient == right.coefficient &&
           left.exponent == right.exponent;
}

Decimal multiply(const Decimal& left, const Decimal& right) {
    if (left.coefficient == 0 || right.coefficient == 0) {
        return Decimal{cpp_int{0}, 0};
    }
    const long long exponent =
        static_cast<long long>(left.exponent) + right.exponent;
    if (exponent < -kMaxDecimalExponent || exponent > kMaxDecimalExponent) {
        throw std::invalid_argument("decimal product exponent is outside the supported range");
    }
    Decimal result{left.coefficient * right.coefficient,
                   static_cast<int>(exponent)};
    normalize(result);
    return result;
}

Decimal multiply_by_integer(const Decimal& value, const cpp_int& factor) {
    if (value.coefficient == 0 || factor == 0) {
        return Decimal{cpp_int{0}, 0};
    }
    Decimal result{value.coefficient * factor, value.exponent};
    normalize(result);
    return result;
}

Decimal add(const Decimal& left, const Decimal& right) {
    if (left.coefficient == 0) {
        return right;
    }
    if (right.coefficient == 0) {
        return left;
    }
    const int common_exponent = std::min(left.exponent, right.exponent);
    const int left_shift = left.exponent - common_exponent;
    const int right_shift = right.exponent - common_exponent;
    if (left_shift > kMaxDecimalExponent || right_shift > kMaxDecimalExponent) {
        throw std::invalid_argument("decimal sum exponent span is too large");
    }
    Decimal result{
        left.coefficient * pow10(left_shift) +
            right.coefficient * pow10(right_shift),
        common_exponent};
    normalize(result);
    return result;
}

double to_double(const Decimal& value, const std::string& name) {
    if (value.coefficient == 0) {
        return 0.0;
    }
    std::string scientific = value.coefficient.convert_to<std::string>();
    if (value.exponent != 0) {
        scientific += "e";
        scientific += std::to_string(value.exponent);
    }
    boost::multiprecision::cpp_dec_float_100 parsed(scientific.c_str());
    const double result = parsed.convert_to<double>();
    if (!std::isfinite(result)) {
        throw std::overflow_error(name + " is not representable as a finite double");
    }
    return result;
}

Rational ratio(const Decimal& numerator, const Decimal& denominator) {
    if (is_zero(denominator)) {
        throw std::invalid_argument("exact ratio denominator must be non-zero");
    }
    if (is_negative(denominator)) {
        throw std::invalid_argument("exact ratio denominator must be positive");
    }
    if (is_zero(numerator)) {
        return Rational{cpp_int{0}, cpp_int{1}};
    }
    cpp_int num = numerator.coefficient;
    cpp_int den = denominator.coefficient;
    int num_exponent = numerator.exponent;
    int den_exponent = denominator.exponent;
    if (num_exponent > den_exponent) {
        num *= pow10(num_exponent - den_exponent);
    } else if (den_exponent > num_exponent) {
        den *= pow10(den_exponent - num_exponent);
    }
    if (den < 0) {
        num = -num;
        den = -den;
    }
    const cpp_int divisor = gcd_cpp_int(num, den);
    if (divisor > 1) {
        num /= divisor;
        den /= divisor;
    }
    return Rational{num, den};
}

}  // namespace lotsolve::exact
