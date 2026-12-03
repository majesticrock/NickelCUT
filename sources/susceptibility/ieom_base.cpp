#include "ieom_base.hpp"

#include "../L.hpp"
#include "../shared/DecouplingChannel.hpp"

#include <boost/math/tools/toms748_solve.hpp>
#include <mrock/utility/Selfconsistency/BroydenSolver.hpp>

#include <algorithm>
#include <cmath>
#include <functional>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace NickelCUT::susceptibility {
template <typename F>
struct selfconsistency_solver_interface {
    F compute;

    std::string info() const { return "Hartree-Fock for iEoM"; }

    void iteration_step(const ieom_base::Vector& init, ieom_base::Vector& result) { compute(init, result); }
};

constexpr double log2 = 0.693147180559945309417232121458;

// Stable log(cosh(x)) for real x.
double log_cosh(double x) noexcept
{
    const double ax = std::abs(x);
    return ax + std::log1p(std::exp(-2.0 * ax)) - log2;
}

// Stable log(sinh(x) / x), for real x.
double log_sinhc(double x) noexcept
{
    const double ax = std::abs(x);
    if (ax < 1e-3) {
        // log(sinh(x)/x) = x²/6 - x⁴/180 + x⁶/2835 + O(x⁸)
        const double x2 = x * x;
        return x2 * (1.0 / 6.0
               + x2 * (-1.0 / 180.0
               + x2 / 2835.0));
    }
    // log(sinh(ax)/ax), written to avoid sinh overflow.
    return ax + std::log1p(-std::exp(-2.0 * ax))
               - std::log(2.0 * ax);
}

//--------------------------------------------------------------------------------//

ieom_base::ieom_base(const FlowContainer& _flow_result, const Model& model)
    : U_matrix{Matrix::Zero(N, N)},
      chi_matrix{Vector::Zero(N)},
      flow_result{&_flow_result},
      epsilon_tilde{flow_result->epsilon_tilde()},
      beta{model.beta} {
    basis_momenta.reserve(N);
    for (momentum k = momentum::begin(); k != momentum::end(); ++k) {
        basis_momenta.push_back(k);
    }
    solve_hartree_fock(model);
}

ieom_base::ieom_base(const ieom_base* const other_instance)
    : U_matrix{Matrix::Zero(N, N)},
      chi_matrix{Vector::Zero(N)},
      occupation_numbers{other_instance->occupation_numbers},
      dispersion{other_instance->dispersion},
      flow_result{other_instance->flow_result},
      epsilon_tilde{other_instance->epsilon_tilde},
      beta{other_instance->beta},
      chemical_potential{other_instance->chemical_potential},
      _found_negative_excitation{false} {
    basis_momenta.reserve(N);
    for (momentum k = momentum::begin(); k != momentum::end(); ++k) {
        basis_momenta.push_back(k);
    }
}

void ieom_base::update(const FlowContainer& _flow_result, const Model& model) {
    flow_result = &_flow_result;
    epsilon_tilde = flow_result->epsilon_tilde();
    _extremal_eigenvalue = 10000.;
    _extremal_eigenvector.setZero(N);
    _extremal_momentum = momentum(-1);
    _found_negative_excitation = false;
    solve_hartree_fock(model);
}

void ieom_base::update(const ieom_base* const other_instance) {
    occupation_numbers = other_instance->occupation_numbers;
    dispersion = other_instance->dispersion;
    flow_result = other_instance->flow_result;
    epsilon_tilde = other_instance->epsilon_tilde;
    chemical_potential = other_instance->chemical_potential;
    _extremal_eigenvalue = 10000.;
    _extremal_eigenvector.setZero(N);
    _extremal_momentum = momentum(-1);
    _found_negative_excitation = false;
}

void ieom_base::fill_matrices(const momentum& x) {
    set_active_basis(x);
    fill_U_matrix(x);
    fill_chi_matrix(x);
}

void ieom_base::set_active_basis(const momentum& x) {
    update_basis(x);
    const Eigen::Index basis_size = static_cast<Eigen::Index>(basis_momenta.size());
    if (U_matrix.rows() != basis_size) {
        U_matrix = Matrix::Zero(basis_size, basis_size);
        chi_matrix = Vector::Zero(basis_size);
    }
}

std::vector<double> ieom_base::compute_static_susceptibility(const momentum& x, const std::vector<Vector>& states) {
    prepare_static(x);

    std::vector<double> result;
    result.reserve(states.size());
    if (chi_matrix.size() == 0) {
        return std::vector<double>(states.size(), 0.0);
    }
    for (const auto& state : states) {
        if (state.size() != chi_matrix.size()) {
            throw std::invalid_argument("The susceptibility state does not match the active momentum basis.");
        }
    }

    Vector inverse_eigenvalues = eigen_solver.eigenvalues();
    for (int i = 0; i < inverse_eigenvalues.size(); ++i) {
        inverse_eigenvalues(i) += 1.; // The matrix to invert is 1+X
        if (inverse_eigenvalues(i) < _extremal_eigenvalue) {
            _extremal_eigenvalue = inverse_eigenvalues(i);
            _extremal_momentum = x;
            _extremal_eigenvector = chi_matrix.asDiagonal() * eigen_solver.eigenvectors().col(i);
        }

        if (inverse_eigenvalues(i) < 0.0) {
            _found_negative_excitation = true;
        }
        if (is_non_zero(inverse_eigenvalues(i))) {
            inverse_eigenvalues(i) = 1. / inverse_eigenvalues(i);
        } else {
            std::cerr << "Warning: Inversion fallback was used!" << std::endl;
            inverse_eigenvalues(i) = 1. / PRECISION;
        }
    }

    for (const auto& state : states) {
        const Vector tmp = eigen_solver.eigenvectors().adjoint() * (chi_matrix.asDiagonal() * state);
        result.push_back(tmp.dot(inverse_eigenvalues.asDiagonal() * tmp));
    }

    return result;
}

std::array<std::vector<double>, number_of_high_symmtry_momenta<L>>
ieom_base::static_susceptibility_at_high_symmetry(const std::vector<Vector>& states) {
    const auto momenta = square_lattice_high_symmetry_path<L>();
    std::array<std::vector<double>, number_of_high_symmtry_momenta<L>> result;

    for (std::size_t i = 0U; i < number_of_high_symmtry_momenta<L>; ++i) {
        result[i] = compute_static_susceptibility(momenta[i], states);
    }

    return result;
}

ieom_base::Vector ieom_base::swave_state() const {
    return Vector::Ones(static_cast<Eigen::Index>(basis_momenta.size())).normalized();
}

ieom_base::Vector ieom_base::dwave_state() const {
    Vector result = Vector::Zero(static_cast<Eigen::Index>(basis_momenta.size()));
    for (std::size_t i = 0; i < basis_momenta.size(); ++i) {
        const momentum& k = basis_momenta[i];
        result(static_cast<Eigen::Index>(i)) = std::cos(k.get_kx()) - std::cos(k.get_ky());
    }
    result.normalize();
    return result;
}

std::array<double, N> ieom_base::get_dispersion() const noexcept {
    return dispersion.as_array();
}

bool ieom_base::found_negative_excitation() const noexcept {
    return _found_negative_excitation;
}

double ieom_base::get_extremal_eigenvalue() const noexcept {
    return _extremal_eigenvalue;
}

std::tuple<double, ieom_base::Vector, ieom_base::momentum> ieom_base::get_extremal_information() const noexcept {
    return {_extremal_eigenvalue, _extremal_eigenvector, _extremal_momentum};
}

double ieom_base::hartree_fock_filling() const noexcept 
{
    return 2. * std::accumulate(this->occupation_numbers.begin(), this->occupation_numbers.end(), double{}) / N;
}

void ieom_base::update_basis(const momentum&) {}

double ieom_base::chi_number(
    const momentum& k,
    const momentum& kx) const noexcept
{
    const double E  = dispersion[k];
    const double Ex = dispersion[kx];

    const double a = 0.5 * beta * E;
    const double b = 0.5 * beta * Ex;
    const double x = a - b;

    const double log_chi =
        std::log(0.5 * beta)
        + log_sinhc(x)
        - log_cosh(a)
        - log_cosh(b);

    return std::exp(log_chi);
}

double ieom_base::chi_pair(
    const momentum& k,
    const momentum& kx) const noexcept
{
    const double E  = dispersion[k];
    const double Ex = dispersion[kx];

    const double a = 0.5 * beta * E;
    const double b = 0.5 * beta * Ex;
    const double x = a + b;

    const double log_chi =
        std::log(0.25 * beta)
        + log_sinhc(x)
        - log_cosh(a)
        - log_cosh(b);

    return std::exp(log_chi);
}


//-----------------------------------------------------//
// Private methods

double ieom_base::compute_chemical_potential(const Model& model, const double target_filling) {
    constexpr double MU_STEP = 0.1;

    auto fit_occupation = [&model, &target_filling, this](double x) {
        double filling{};
        for (int i = 0; i < N; ++i) {
            filling += model.fermi_function(dispersion[i] - x);
        }
        filling *= 2. / N;
        return target_filling - filling;
    };

    double definitly_too_small = chemical_potential;
    double definitly_too_large = chemical_potential;

    double current_deviation = fit_occupation(chemical_potential);
    // In the unlikely case we have a perfect hit, we don't need to work.
    if (is_zero(current_deviation)) return chemical_potential;

    // We are in a non-symmetry-broken state, so the filling is a monotone function of mu 
    if (current_deviation < 0.0) {
        // filling > target_filling => mu must be lowered
        definitly_too_large = chemical_potential;
        do {
            definitly_too_small -= MU_STEP;
            current_deviation = fit_occupation(definitly_too_small);
            if (definitly_too_small < -16.) {
                throw std::runtime_error("definitly_too_small ran below -2 * band width!");
            }
        } while (current_deviation < 0.0);
        if (is_zero(current_deviation)) {
            chemical_potential = definitly_too_small;
            return definitly_too_small;
        }
    }
    else {
        // filling < target_filling => mu must be increased
        definitly_too_small = chemical_potential;
        do {
            definitly_too_large += MU_STEP;
            current_deviation = fit_occupation(definitly_too_large);
            if (definitly_too_large > 16.) {
                throw std::runtime_error("definitly_too_large ran above 2 * band width!");
            }
        } while (current_deviation > 0.0);
        if (is_zero(current_deviation)) {
            chemical_potential = definitly_too_large;
            return definitly_too_large;
        }
    }

    std::uintmax_t boost_max_it{100U};
    // boost::math::tools::eps_tolerance<double>(36) corresponds to about 2.91e-11
    const auto best_mu =
         boost::math::tools::toms748_solve(fit_occupation, definitly_too_small, definitly_too_large,
                                              boost::math::tools::eps_tolerance<double>(36), boost_max_it);

    const double low  = std::abs(fit_occupation(best_mu.first));
    const double mid  = std::abs(fit_occupation(0.5 * (best_mu.first + best_mu.second)));
    const double high = std::abs(fit_occupation(best_mu.second));

    double mu = best_mu.first;
    double min_deviation = low;
            
    if (mid < min_deviation) {
        mu = 0.5 * (best_mu.first + best_mu.second);
        min_deviation = mid;
    }
    
    if (high < min_deviation) {
        mu = best_mu.second;
    }
    
    chemical_potential = mu;
    return mu;
}

void ieom_base::solve_hartree_fock(const Model& model) {
    const auto& storage_indices = SingleParticleDataFrame::storage_indices();
    const auto& independent_indices = SingleParticleDataFrame::independent_indices();
    Vector self_energy(SingleParticleDataFrame::independent_size());
    for (int i = 0; i < self_energy.size(); ++i) {
        const std::size_t momentum = independent_indices[i];
        self_energy[i] = flow_result->dispersion(momentum) - epsilon_tilde[momentum];
    }

    const auto set_dispersion = [this, &storage_indices](const Vector& values, double shift) {
        for (int i = 0; i < N; ++i) {
            dispersion[i] = epsilon_tilde[i] + values[storage_indices[i]] - shift;
        }
    };
    const auto compute_occupation_numbers = [this, &model]() {
        for (int i = 0; i < N; ++i) {
            occupation_numbers[i] = model.fermi_function(dispersion[i] - chemical_potential);
        }
    };

    const auto [differing, same] = DecouplingChannel::SingleParticleEnergy(*flow_result);

    const auto compute_self_energy = [&](const Vector& init, Vector& result) {
        set_dispersion(init, 0.0);
        compute_occupation_numbers();
        result.setZero(SingleParticleDataFrame::independent_size());
        for (int independent_pos = 0; independent_pos < result.size(); ++independent_pos) {
            const int i = static_cast<int>(independent_indices[independent_pos]);
            for (int j = 0; j < N; ++j) {
                // 1/N is contained in the interaction itself, and we assume spin invariance
                result(independent_pos) += (differing(i, j) + same(i, j)) * occupation_numbers[j];
            }
        }
        self_energy = 0.5 * (self_energy + result);
        set_dispersion(self_energy, 0.0);
        chemical_potential = compute_chemical_potential(model, model.filling);
        result -= self_energy;
    };
    selfconsistency_solver_interface interface(compute_self_energy);

    auto selfconsistency_solver =
        mrock::utility::Selfconsistency::make_broyden<double>(&interface, &self_energy, 400, 1e-6);
    mrock::utility::Selfconsistency::ConvergenceInfo<double> convergence =
        selfconsistency_solver.compute(true, 600, 1e-10);

    if (!convergence.converged) {
        std::cout << "Hartree-Fock calculations did not converge. Retrying..." << std::endl;
        convergence = selfconsistency_solver.compute(true, 600, 1e-10);

        if (!convergence.converged) {
            throw std::runtime_error("Hartree-Fock calculations did not converge even after retry.");
        }
    }
    
    set_dispersion(self_energy, 0.0);
    compute_occupation_numbers();
    set_dispersion(self_energy, chemical_potential);
}

void ieom_base::prepare_static(const momentum& x) {
    fill_matrices(x);
    if (chi_matrix.size() == 0) {
        return;
    }
    const double matrix_norm = U_matrix.norm();
    const double antihermitian_norm = (U_matrix - U_matrix.adjoint()).norm();
    const double hermiticity_error = matrix_norm == 0.0 ? antihermitian_norm : antihermitian_norm / matrix_norm;
    if (is_non_zero(hermiticity_error)) {
        throw std::runtime_error("U_matrix is not Hermitian! ||U-U^+|| / ||U|| = " + std::to_string(hermiticity_error));
    }
    for (auto& chi : chi_matrix) {
        chi = std::sqrt(chi);
    }
    eigen_solver.compute(chi_matrix.asDiagonal() * U_matrix * chi_matrix.asDiagonal());
}

ChiContainer::ChiContainer(const Eigen::VectorXd& eigen_energies, std::size_t n_states)
    : energies(eigen_energies.data(), eigen_energies.data() + eigen_energies.size()) {
    weights.reserve(n_states);
}

void to_json(nlohmann::json& j, const ChiContainer& container) noexcept {
    j = nlohmann::json{{"energies", container.energies}, {"weights", container.weights}};
}

}  // namespace NickelCUT::susceptibility