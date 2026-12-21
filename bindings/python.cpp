#include <lotsolve/lotsolve.hpp>

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <cmath>
#include <string>
#include <type_traits>
#include <unordered_set>

namespace py = pybind11;
namespace {

template <typename T>
T read(py::handle value, const std::string& field) {
    if constexpr (std::is_same_v<T, bool>) {
        if (!PyBool_Check(value.ptr())) {
            throw py::type_error(field + " must be a bool");
        }
    } else if constexpr (std::is_integral_v<T>) {
        if (!PyLong_Check(value.ptr()) || PyBool_Check(value.ptr())) {
            throw py::type_error(field + " must be an integer");
        }
        try {
            return py::cast<T>(value);
        } catch (const py::cast_error&) {
            throw py::value_error(field + " is out of integer range");
        }
    } else if constexpr (std::is_same_v<T, double>) {
        if (PyBool_Check(value.ptr()) ||
            (!PyLong_Check(value.ptr()) && !PyFloat_Check(value.ptr()))) {
            throw py::type_error(field + " must be a number");
        }
        const double number = PyFloat_AsDouble(value.ptr());
        if (PyErr_Occurred()) {
            throw py::error_already_set();
        }
        if (!std::isfinite(number)) {
            throw py::value_error(field + " must be finite");
        }
        return number;
    } else if constexpr (std::is_same_v<T, std::string>) {
        if (!PyUnicode_Check(value.ptr())) {
            throw py::type_error(field + " must be a string");
        }
    }
    return py::cast<T>(value);
}

template <typename T, typename Parse>
std::vector<T> read_list(py::handle value, const std::string& field, Parse parse) {
    if (!PyList_Check(value.ptr())) {
        throw py::type_error(field + " must be a list");
    }
    const auto list = py::reinterpret_borrow<py::list>(value);
    std::vector<T> result;
    result.reserve(list.size());
    for (const auto item : list) {
        result.push_back(parse(item, field + "[" + std::to_string(result.size()) + "]"));
    }
    return result;
}

class Fields {
public:
    Fields(py::handle value, const std::string& path)
        : path_(path) {
        if (!PyDict_Check(value.ptr())) {
            throw py::type_error(path + " must be a dictionary");
        }
        values_ = py::reinterpret_borrow<py::dict>(value);
    }

    template <typename T, typename Parse = decltype(&read<T>)>
    void get(const char* key, T& target, Parse parse = read<T>, bool required = false) {
        known_.insert(key);
        const std::string field = path_ + "." + key;
        if (values_.contains(key)) {
            target = parse(values_[key], field);
        } else if (required) {
            throw py::value_error("missing " + field);
        }
    }

    void check_unknown() const {
        for (const auto& [key, value] : values_) {
            const auto name = read<std::string>(key, path_ + " key");
            if (!known_.contains(name)) {
                throw py::value_error("unknown field " + path_ + "." + name);
            }
        }
    }

private:
    py::dict values_;
    std::string path_;
    std::unordered_set<std::string> known_;
};

using namespace lotsolve;

Rounding read_rounding(py::handle value, const std::string& field) {
    const auto name = read<std::string>(value, field);
    if (name == "half_up") return Rounding::HalfUp;
    if (name == "ceiling") return Rounding::Ceiling;
    if (name == "floor") return Rounding::Floor;
    throw py::value_error(field + " must be half_up, ceiling or floor");
}

std::vector<double> read_numbers(py::handle value, const std::string& field) {
    return read_list<double>(value, field, read<double>);
}

#define READ_FIELD(name) fields.get(#name, data.name)

Fees read_fees(py::handle value, const std::string& path) {
    Fields fields(value, path);
    Fees data;
    fields.get("rounding", data.rounding, read_rounding);
    READ_FIELD(rounding_unit);
    READ_FIELD(minimum_commission);
    READ_FIELD(commission_rate);
    READ_FIELD(sell_tax_rate);
    READ_FIELD(buy_other_rate);
    READ_FIELD(sell_other_rate);
    READ_FIELD(buy_slippage_rate);
    READ_FIELD(sell_slippage_rate);
    fields.check_unknown();
    return data;
}

Asset read_asset(py::handle value, const std::string& path) {
    Fields fields(value, path);
    Asset data;
    fields.get("price", data.price, read<double>, true);
    READ_FIELD(name);
    READ_FIELD(effective_alpha);
    READ_FIELD(specific_variance);
    READ_FIELD(current_shares);
    READ_FIELD(sellable_shares);
    READ_FIELD(max_net_buy);
    READ_FIELD(buy_allowed);
    READ_FIELD(sell_allowed);
    READ_FIELD(buy_increment);
    READ_FIELD(sell_increment);
    READ_FIELD(min_buy_shares);
    READ_FIELD(min_sell_shares);
    READ_FIELD(odd_lot_sell);
    fields.get("factor_loadings", data.factor_loadings, read_numbers);
    fields.check_unknown();
    return data;
}

Problem read_problem(py::handle value) {
    Fields fields(value, "problem");
    Problem data;
    fields.get("assets", data.assets, [](py::handle list, const std::string& path) {
        return read_list<Asset>(list, path, read_asset);
    }, true);
    fields.get("planning_notional", data.planning_notional, read<double>, true);
    fields.get("factor_covariance", data.factor_covariance, read_numbers);
    fields.get("variance_cap", data.variance_cap,
               [](py::handle cap, const std::string& path) -> std::optional<double> {
                   if (cap.is_none()) return std::nullopt;
                   return read<double>(cap, path);
               });
    fields.get("fees", data.fees, read_fees);
    READ_FIELD(risk_penalty);
    READ_FIELD(allowed_under);
    READ_FIELD(allowed_over);
    READ_FIELD(turnover_penalty);
    fields.check_unknown();
    return data;
}

Options read_options(py::handle value) {
    Fields fields(value, "options");
    Options data;
    READ_FIELD(time_limit_seconds);
    READ_FIELD(iterations);
    READ_FIELD(max_states);
    READ_FIELD(warm_start_old_holdings);
    fields.check_unknown();
    return data;
}
#undef READ_FIELD

py::dict fraction(const Fraction& value) {
    py::dict result;
    result["numerator"] = value.numerator;
    result["denominator"] = value.denominator;
    return result;
}

py::object fraction(const std::optional<Fraction>& value) {
    if (value) return fraction(*value);
    return py::none();
}

py::dict to_dict(const Result& result) {
    py::dict data;
#define WRITE_FIELD(name) data[#name] = py::cast(result.name)
    WRITE_FIELD(has_solution);
    WRITE_FIELD(optimal);
    WRITE_FIELD(timed_out);
    WRITE_FIELD(search_timed_out);
    WRITE_FIELD(certificate_timed_out);
    WRITE_FIELD(shares);
    WRITE_FIELD(market_value);
    WRITE_FIELD(fee);
    WRITE_FIELD(objective);
    WRITE_FIELD(upper_bound);
    WRITE_FIELD(gap);
    WRITE_FIELD(elapsed_seconds);
    WRITE_FIELD(search_seconds);
    WRITE_FIELD(certificate_seconds);
    WRITE_FIELD(search_states);
    WRITE_FIELD(proof_states);
    WRITE_FIELD(proof_method);
    WRITE_FIELD(warm_start_used);
    WRITE_FIELD(first_feasible_seconds);
    WRITE_FIELD(iterations);
    WRITE_FIELD(promoted);
#undef WRITE_FIELD
    data["exact_market_value"] = fraction(result.exact_market_value);
    data["exact_fee"] = fraction(result.exact_fee);
    data["exact_objective"] = fraction(result.exact_objective);
    data["exact_upper_bound"] = fraction(result.exact_upper_bound);
    data["exact_gap"] = fraction(result.exact_gap);
    return data;
}

}  // namespace

PYBIND11_MODULE(_native, module) {
    module.def("solve", [](py::dict problem, py::dict options) {
        const auto native_problem = read_problem(problem);
        const auto native_options = read_options(options);
        Result result;
        {
            py::gil_scoped_release release;
            result = lotsolve::solve(native_problem, native_options);
        }
        return to_dict(result);
    }, py::arg("problem").noconvert(), py::arg("options").noconvert() = py::dict{});
}
