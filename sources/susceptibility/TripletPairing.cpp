#include "TripletPairing.hpp"

#include <cassert>
#include <cmath>
#include <limits>
#include <utility>

namespace NickelCUT::susceptibility {
TripletPairing::TripletPairing(const FlowContainer& _flow_result, const Model& model)
    : ieom_base(_flow_result, model) {}

TripletPairing::TripletPairing(const ieom_base* const other_instance) : ieom_base(other_instance) {}

std::vector<TripletPairing::momentum> TripletPairing::reduced_basis(const momentum& x) {
    std::vector<momentum> result;
    result.reserve(N / 2);
    for (momentum k = momentum::begin(); k != momentum::end(); ++k) {
        const momentum partner = -k - x;
        if (k.get_position() < partner.get_position()) {
            result.push_back(k);
        }
    }
    return result;
}

void TripletPairing::update_basis(const momentum& x) {
    basis_momenta = reduced_basis(x);
}

void TripletPairing::fill_U_matrix(const momentum& x) {
    set_active_basis(x);
    for (std::size_t row = 0; row < basis_momenta.size(); ++row) {
        const momentum& k = basis_momenta[row];
        for (std::size_t column = 0; column < basis_momenta.size(); ++column) {
            const momentum& p = basis_momenta[column];
            U_matrix(static_cast<Eigen::Index>(row), static_cast<Eigen::Index>(column)) =
                2. * (flow_result->interactions_same_spin(p, -p - x, k - p) -
                      flow_result->interactions_same_spin(-p, p + x, k + p + x));
        }
    }
}

void TripletPairing::fill_chi_matrix(const momentum& x) {
    set_active_basis(x);
    for (std::size_t i = 0; i < basis_momenta.size(); ++i) {
        const momentum& k = basis_momenta[i];
        chi_matrix(static_cast<Eigen::Index>(i)) = chi_pair(k, k + x);
    }
}

std::array<TripletPairing::Vector, 2> TripletPairing::pwave_states(const momentum& transfer) const {
    const auto basis = reduced_basis(transfer);
    std::array<Vector, 2> states{Vector::Zero(static_cast<Eigen::Index>(basis.size())),
                                 Vector::Zero(static_cast<Eigen::Index>(basis.size()))};
    for (std::size_t i = 0; i < basis.size(); ++i) {
        const momentum& k = basis[i];
        states[0](static_cast<Eigen::Index>(i)) = std::sin(k.get_kx() + transfer.get_kx() / 2.0);
        states[1](static_cast<Eigen::Index>(i)) = std::sin(k.get_ky() + transfer.get_ky() / 2.0);
    }
    for (auto& state : states) {
        const double norm = state.norm();
        if (norm > std::numeric_limits<double>::epsilon()) {
            state /= norm;
        }
    }
    return states;
}

std::tuple<double, ieom_base::Vector, ieom_base::momentum> TripletPairing::get_extremal_information() const noexcept {
    const auto [eigenvalue, reduced_mode, x] = ieom_base::get_extremal_information();
    Vector full_mode = Vector::Zero(N);
    if (x.get_position() < 0) {
        return {eigenvalue, std::move(full_mode), x};
    }

    const auto basis = reduced_basis(x);
    assert(static_cast<Eigen::Index>(basis.size()) == reduced_mode.size());
    for (std::size_t i = 0; i < basis.size(); ++i) {
        const momentum& k = basis[i];
        const momentum partner = -k - x;
        const double amplitude = reduced_mode(static_cast<Eigen::Index>(i));
        full_mode(k.get_position()) = amplitude;
        full_mode(partner.get_position()) = -amplitude;
    }
    return {eigenvalue, std::move(full_mode), x};
}

}  // namespace NickelCUT::susceptibility
