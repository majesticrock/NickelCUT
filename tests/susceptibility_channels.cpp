#include "../sources/susceptibility/Charge.hpp"
#include "../sources/susceptibility/SC.hpp"
#include "../sources/susceptibility/Spin.hpp"
#include "../sources/susceptibility/TripletPairing.hpp"
#include "../sources/shared/FlowContainer.hpp"
#include "../sources/shared/Model.hpp"

#include <mrock/utility/InputFileReader.hpp>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>

namespace {
using namespace NickelCUT;
using namespace NickelCUT::susceptibility;

class InspectableSC : public SC {
public:
    using SC::SC;

    const Matrix& interaction_matrix() const noexcept { return U_matrix; }
    const Vector& sqrt_bare_susceptibility() const noexcept { return chi_matrix; }
    const Eigen::SelfAdjointEigenSolver<Matrix>& solver() const noexcept { return eigen_solver; }
};

class InspectableCharge : public Charge {
public:
    using Charge::Charge;

    const Matrix& interaction_matrix() const noexcept { return U_matrix; }
};

class InspectableSpin : public Spin {
public:
    using Spin::Spin;

    const Matrix& interaction_matrix() const noexcept { return U_matrix; }
};

class InspectableTripletPairing : public TripletPairing {
public:
    using TripletPairing::TripletPairing;

    const Matrix& interaction_matrix() const noexcept { return U_matrix; }
    const std::vector<momentum>& basis() const noexcept { return basis_momenta; }
    Eigen::Index eigenvector_count() const noexcept { return eigen_solver.eigenvalues().size(); }
};

double differing_spin_interaction(const momentum_iterator<L>& k,
                                  const momentum_iterator<L>& p,
                                  const momentum_iterator<L>& q) {
    const double dx = k.get_kx() - p.get_kx();
    const double dy = k.get_ky() - p.get_ky();
    const double qx = q.get_kx();
    const double qy = q.get_ky();
    return 1e-3 * (2.0 + std::cos(dx) + std::cos(dy) +
                   std::cos(dx + 2.0 * qx) + std::cos(dy + 2.0 * qy));
}

double same_spin_interaction(const momentum_iterator<L>& k,
                             const momentum_iterator<L>& p,
                             const momentum_iterator<L>& q) {
    const double incoming_x = std::sin(k.get_kx()) - std::sin(p.get_kx());
    const double incoming_y = std::sin(k.get_ky()) - std::sin(p.get_ky());
    const double outgoing_x = std::sin((k + q).get_kx()) - std::sin((p - q).get_kx());
    const double outgoing_y = std::sin((k + q).get_ky()) - std::sin((p - q).get_ky());
    return 1e-4 * (incoming_x * outgoing_x + incoming_y * outgoing_y);
}

bool close(double lhs, double rhs) {
    return std::abs(lhs - rhs) <= 1e-12;
}

void check_triplet_basis(const FlowContainer& flow, const ieom_base* reference, const momentum_iterator<L>& transfer) {
    InspectableTripletPairing triplet(reference);
    const auto triplet_susceptibility = triplet.compute_static_susceptibility(transfer, {});
    if (!triplet_susceptibility.empty()) {
        throw std::runtime_error("The triplet eigenvalue-only scan unexpectedly returned projected susceptibilities.");
    }

    std::size_t fixed_pairs = 0;
    for (auto k = momentum_iterator<L>::begin(); k != momentum_iterator<L>::end(); ++k) {
        const auto partner = -k - transfer;
        if (k == partner) {
            ++fixed_pairs;
        }
    }
    if (triplet.basis().size() != (N - fixed_pairs) / 2 ||
        triplet.eigenvector_count() != static_cast<Eigen::Index>(triplet.basis().size())) {
        throw std::runtime_error("The triplet kernel did not use one representative per nonzero pair.");
    }
    if (triplet.basis().empty()) {
        const auto p_states = triplet.pwave_states(transfer);
        if (p_states[0].size() != 0 || p_states[1].size() != 0) {
            throw std::runtime_error("Triplet p-wave states do not match an empty reduced basis.");
        }
        return;
    }

    const auto p_states = triplet.pwave_states(transfer);
    if (p_states[0].size() != static_cast<Eigen::Index>(triplet.basis().size()) ||
        p_states[1].size() != static_cast<Eigen::Index>(triplet.basis().size())) {
        throw std::runtime_error("Triplet p-wave states do not match the reduced momentum basis.");
    }
    Eigen::VectorXd expected_px = Eigen::VectorXd::Zero(p_states[0].size());
    Eigen::VectorXd expected_py = Eigen::VectorXd::Zero(p_states[1].size());
    for (std::size_t i = 0; i < triplet.basis().size(); ++i) {
        const auto& k = triplet.basis()[i];
        expected_px(static_cast<Eigen::Index>(i)) = std::sin(k.get_kx() + transfer.get_kx() / 2.0);
        expected_py(static_cast<Eigen::Index>(i)) = std::sin(k.get_ky() + transfer.get_ky() / 2.0);
    }
    if (expected_px.norm() > std::numeric_limits<double>::epsilon()) {
        expected_px.normalize();
    }
    if (expected_py.norm() > std::numeric_limits<double>::epsilon()) {
        expected_py.normalize();
    }
    if ((p_states[0] - expected_px).norm() > 1e-12 || (p_states[1] - expected_py).norm() > 1e-12) {
        throw std::runtime_error("Triplet projected states are not the expected p-wave form factors.");
    }

    triplet.fill_U_matrix(transfer);
    for (std::size_t row = 0; row < triplet.basis().size(); ++row) {
        const auto& k = triplet.basis()[row];
        const auto partner = -k - transfer;
        if (k.get_position() >= partner.get_position()) {
            throw std::runtime_error("A triplet basis entry is not the canonical pair representative.");
        }
        for (std::size_t column = 0; column < triplet.basis().size(); ++column) {
            const auto& p = triplet.basis()[column];
            const double expected =
                2.0 * (flow.interactions_same_spin(p, -p - transfer, k - p) -
                       flow.interactions_same_spin(-p, p + transfer, k + p + transfer));
            if (!close(triplet.interaction_matrix()(row, column), expected)) {
                throw std::runtime_error("The triplet interaction matrix disagrees with its documented formula.");
            }
        }
    }

    const auto [triplet_eigenvalue, full_mode, triplet_transfer] = triplet.get_extremal_information();
    if (!std::isfinite(triplet_eigenvalue) || full_mode.size() != N || triplet_transfer != transfer) {
        throw std::runtime_error("The triplet extremal information was not promoted to the full momentum grid.");
    }
    for (auto k = momentum_iterator<L>::begin(); k != momentum_iterator<L>::end(); ++k) {
        const auto partner = -k - transfer;
        const double expected_partner = (k == partner) ? 0.0 : -full_mode(k.get_position());
        if (!close(full_mode(partner.get_position()), expected_partner)) {
            throw std::runtime_error("Triplet eigenvector duplicates do not have opposite signs.");
        }
    }
}

void check_channel_matrices(const FlowContainer& flow, const Model& model) {
    InspectableSC sc(flow, model);
    InspectableCharge charge(&sc);
    InspectableSpin spin(&sc);

    auto transfer = momentum_iterator<L>::begin();
    ++transfer;
    sc.fill_U_matrix(transfer);
    charge.fill_U_matrix(transfer);
    spin.fill_U_matrix(transfer);

    double difference_from_old_pairing_formula = 0.0;
    for (auto k = momentum_iterator<L>::begin(); k != momentum_iterator<L>::end(); ++k) {
        for (auto p = momentum_iterator<L>::begin(); p != momentum_iterator<L>::end(); ++p) {
            const double expected_pairing =
                2.0 * flow.interactions_differing_spin(p, -p - transfer, k - p);
            const double old_pairing =
                2.0 * flow.interactions_differing_spin(k, p + transfer, transfer);
            const double direct = flow.interactions_differing_spin(k, p + transfer, transfer);
            const double exchange = flow.interactions_same_spin(k, p + transfer, p - k);
            const double parallel = flow.interactions_same_spin(k, p + transfer, transfer);
            const double expected_charge = direct + parallel - exchange;
            const double expected_spin = -direct + parallel - exchange;
            const auto row = k.get_position();
            const auto column = p.get_position();

            if (!close(sc.interaction_matrix()(row, column), expected_pairing) ||
                !close(charge.interaction_matrix()(row, column), expected_charge) ||
                !close(spin.interaction_matrix()(row, column), expected_spin)) {
                throw std::runtime_error("A channel interaction matrix disagrees with its documented formula.");
            }
            difference_from_old_pairing_formula =
                std::max(difference_from_old_pairing_formula, std::abs(expected_pairing - old_pairing));
        }
    }

    if (difference_from_old_pairing_formula < 1e-8) {
        throw std::runtime_error("The test interaction does not distinguish the pairing-channel momentum mapping.");
    }

    const auto susceptibility = sc.compute_static_susceptibility(transfer, {sc.swave_state()});
    if (susceptibility.size() != 1 || !std::isfinite(susceptibility.front())) {
        throw std::runtime_error("The pairing-channel static susceptibility is not finite.");
    }
    const auto charge_susceptibility = charge.compute_static_susceptibility(transfer, {charge.swave_state()});
    const auto spin_susceptibility = spin.compute_static_susceptibility(transfer, {spin.swave_state()});
    if (charge_susceptibility.size() != 1 || !std::isfinite(charge_susceptibility.front()) ||
        spin_susceptibility.size() != 1 || !std::isfinite(spin_susceptibility.front())) {
        throw std::runtime_error("A density-channel static susceptibility is not finite.");
    }

    const auto extremal_information = sc.get_extremal_information();
    const double extremal_value = std::get<0>(extremal_information);
    const auto& reported_mode = std::get<1>(extremal_information);
    Eigen::Index minimum_index{};
    const double minimum_eigenvalue = sc.solver().eigenvalues().minCoeff(&minimum_index);
    const ieom_base::Vector symmetric_mode = sc.solver().eigenvectors().col(minimum_index);
    const ieom_base::Vector expected_mode = sc.sqrt_bare_susceptibility().asDiagonal() * symmetric_mode;
    if (!close(extremal_value, minimum_eigenvalue + 1.0) ||
        (reported_mode - expected_mode).norm() > 1e-10) {
        throw std::runtime_error("The extremal mode was not transformed back to the susceptibility basis.");
    }

    const ieom_base::Vector bare_susceptibility = sc.sqrt_bare_susceptibility().array().square().matrix();
    const ieom_base::Matrix original_kernel = bare_susceptibility.asDiagonal() * sc.interaction_matrix();
    if ((original_kernel * reported_mode - minimum_eigenvalue * reported_mode).norm() > 1e-9) {
        throw std::runtime_error("The reported mode is not an eigenvector of chi0 times the interaction matrix.");
    }
    check_triplet_basis(flow, &sc, Gamma<L>);
    auto nonzero_transfer = momentum_iterator<L>::begin();
    ++nonzero_transfer;
    check_triplet_basis(flow, &sc, nonzero_transfer);
}
}  // namespace

int main() {
    const std::string config_path =
        std::string(NICKELCUT_SOURCE_DIR) + "/params/half_filled.config";
    mrock::utility::InputFileReader input(config_path);
    const NickelCUT::Model model(input);
    NickelCUT::FlowContainer flow(model);

    for (auto k = NickelCUT::momentum_iterator<NickelCUT::L>::begin();
         k != NickelCUT::momentum_iterator<NickelCUT::L>::end(); ++k) {
        for (auto p = NickelCUT::momentum_iterator<NickelCUT::L>::begin();
             p != NickelCUT::momentum_iterator<NickelCUT::L>::end(); ++p) {
            for (auto q = NickelCUT::momentum_iterator<NickelCUT::L>::begin();
                 q != NickelCUT::momentum_iterator<NickelCUT::L>::end(); ++q) {
                flow.interactions_differing_spin(k, p, q) = differing_spin_interaction(k, p, q);
                flow.interactions_same_spin(k, p, q) = same_spin_interaction(k, p, q);
            }
        }
    }

    check_channel_matrices(flow, model);

    NickelCUT::FlowContainer bare_hubbard_flow(model);
    InspectableTripletPairing bare_triplet(bare_hubbard_flow, model);
    auto transfer = NickelCUT::momentum_iterator<NickelCUT::L>::begin();
    ++transfer;
    bare_triplet.compute_static_susceptibility(transfer, {});
    if (!close(std::get<0>(bare_triplet.get_extremal_information()), 1.0)) {
        throw std::runtime_error("A vanishing triplet interaction should have a finite unit instability denominator.");
    }
    return 0;
}
