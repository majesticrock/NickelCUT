#include "Susceptibility.hpp"

#include "../ExtractionContainer.hpp"
#include "../../shared/Model.hpp"
#include "../../shared/FlowContainer.hpp"

#include "../FlowExceptions.hpp"

#include <cmath>
#include <utility>

namespace NickelCUT::flow::BookKeeper {
Susceptibility::Susceptibility(const FlowContainer& initial_flow_state,
                       FlowEquation& flow_equation,
                       double _band_width,
                       double _dl,
                       std::chrono::minutes::rep _max_runtime_duration,
                   const Model& _model)
    : base(initial_flow_state, flow_equation, _band_width, _dl, _max_runtime_duration),
    model(_model),
    ieom_sc(initial_flow_state, model),
    ieom_triplet(&ieom_sc),
    ieom_charge(&ieom_sc),
    ieom_spin(&ieom_sc),
    states({ieom_sc.swave_state(), ieom_sc.dwave_state()})
{
    compute_static_ieom();
}

void Susceptibility::print_final(const FlowContainer& x, double l) {
    if (!basic_wrap_up(x, l)) {
        return;
    }
    ieom_sc.update(x, model);
    ieom_triplet.update(&ieom_sc);
    ieom_charge.update(&ieom_sc);
    ieom_spin.update(&ieom_sc);
    compute_static_ieom();
}

void Susceptibility::operator()(const FlowContainer& x, double l) {
    if (!no_throw_basic_processing(x, l)) {
        return;
    }
    ieom_sc.update(x, model);
    ieom_triplet.update(&ieom_sc);
    ieom_charge.update(&ieom_sc);
    ieom_spin.update(&ieom_sc);
    compute_static_ieom();

    if (extremal_sc_eigenvalues.size() < 2U) return;
    const double total_ev_shift = std::abs(compute_lambda_ex_derivative());
    if (extremal_sc_eigenvalues.size() == 2U) {
        initial_lambda_ex_derivative = total_ev_shift;
    }
    const double rel_shift = total_ev_shift / initial_lambda_ex_derivative;
    std::cout << "d/dl lambda_ex / lambda_ex(0)= " << rel_shift << std::endl;

    // If all channels display a negative eigenvalue, we assume that we neglect to many high-order fluctuations
    // and interrupt the flow before acrueing more errors.
    //if (extremal_charge_eigenvalues.back() < 0.0 
    //    && extremal_sc_eigenvalues.back() < 0.0
    //    && extremal_spin_eigenvalues.back() < 0.0) 
    //{
    //    throw NegativeSusceptibilitiesException(l);
    //}

    // If the shift surpasses half the initial shift, we treat it as non-convergent.
    // We must also guard against too early interruptions because the shifts in the beginning are fairly large
    // and may surpass this threshold. l=0.5 seems to be a good value
    if (rel_shift > 5. && l > 0.5) {
        throw UnreliableSusceptibilityException(l);
    }
    // If the shift is less than 0.1% of the initial shift, we treat it as convergent.
    //if (rel_shift < 0.001) {
    //    if (previous_was_stable) {
    //        throw ConvergedSusceptibilityException(l);
    //    }
    //    else {
    //        previous_was_stable = true;
    //    }
    //}
    //else {
    //    previous_was_stable = false;
    //}
}

void Susceptibility::compute_static_ieom() {
    sc_susceptibilities.push_back(ieom_sc.static_susceptibility_at_high_symmetry(states));
    spin_susceptibilities.push_back(ieom_spin.static_susceptibility_at_high_symmetry(states));
    charge_susceptibilities.push_back(ieom_charge.static_susceptibility_at_high_symmetry(states));

    static_chi_container triplet_results;
    const auto momenta = square_lattice_high_symmetry_path<L>();
    for (std::size_t i = 0; i < momenta.size(); ++i) {
        const auto p_states = ieom_triplet.pwave_states(momenta[i]);
        triplet_results[i] = ieom_triplet.compute_static_susceptibility(
            momenta[i], {p_states[0], p_states[1]});
    }
    triplet_susceptibilities.push_back(std::move(triplet_results));

    {
        const auto [value, vector, momentum] = ieom_sc.get_extremal_information();
        extremal_sc_eigenvalues.push_back(value);
        extremal_sc_eigenvectors.push_back(std::vector<double>(vector.begin(), vector.end()));
        extremal_sc_momenta.push_back(std::pair<int, int>(momentum._x, momentum._y));
    }
    {
        const auto [value, vector, momentum] = ieom_triplet.get_extremal_information();
        extremal_triplet_eigenvalues.push_back(value);
        extremal_triplet_eigenvectors.push_back(std::vector<double>(vector.begin(), vector.end()));
        extremal_triplet_momenta.push_back(std::pair<int, int>(momentum._x, momentum._y));
    }
    {
        const auto [value, vector, momentum] = ieom_charge.get_extremal_information();
        extremal_charge_eigenvalues.push_back(value);
        extremal_charge_eigenvectors.push_back(std::vector<double>(vector.begin(), vector.end()));
        extremal_charge_momenta.push_back(std::pair<int, int>(momentum._x, momentum._y));
    }
    {
        const auto [value, vector, momentum] = ieom_spin.get_extremal_information();
        extremal_spin_eigenvalues.push_back(value);
        extremal_spin_eigenvectors.push_back(std::vector<double>(vector.begin(), vector.end()));
        extremal_spin_momenta.push_back(std::pair<int, int>(momentum._x, momentum._y));
    }

}

double Susceptibility::compute_lambda_ex_derivative() noexcept {
    const double dl     = (*(l_times.rbegin()) - *(l_times.rbegin() + 1));
    const double sc     = (*(extremal_sc_eigenvalues.rbegin()) - *(extremal_sc_eigenvalues.rbegin() + 1)) / dl;
    const double triplet =
        (*(extremal_triplet_eigenvalues.rbegin()) - *(extremal_triplet_eigenvalues.rbegin() + 1)) / dl;
    const double charge = (*(extremal_charge_eigenvalues.rbegin()) - *(extremal_charge_eigenvalues.rbegin() + 1)) / dl;
    const double spin   = (*(extremal_spin_eigenvalues.rbegin()) - *(extremal_spin_eigenvalues.rbegin() + 1)) / dl;
    
    return std::sqrt(sc * sc + triplet * triplet + charge * charge + spin * spin);
}

void to_json(nlohmann::json& j, const Susceptibility& book_keeper) noexcept {
    j = book_keeper.convert_to_json();
    j.update({
        {"sc_susceptibilities", book_keeper.sc_susceptibilities},
        {"triplet_susceptibilities", book_keeper.triplet_susceptibilities},
        {"charge_susceptibilities", book_keeper.charge_susceptibilities},
        {"spin_susceptibilities", book_keeper.spin_susceptibilities},
        {"extremal_sc_eigenvalues", book_keeper.extremal_sc_eigenvalues},
        {"extremal_triplet_eigenvalues", book_keeper.extremal_triplet_eigenvalues},
        {"extremal_charge_eigenvalues", book_keeper.extremal_charge_eigenvalues},
        {"extremal_spin_eigenvalues", book_keeper.extremal_spin_eigenvalues},
        {"extremal_sc_eigenvectors", book_keeper.extremal_sc_eigenvectors},
        {"extremal_triplet_eigenvectors", book_keeper.extremal_triplet_eigenvectors},
        {"extremal_charge_eigenvectors", book_keeper.extremal_charge_eigenvectors},
        {"extremal_spin_eigenvectors", book_keeper.extremal_spin_eigenvectors},
        {"extremal_sc_momenta", book_keeper.extremal_sc_momenta},
        {"extremal_triplet_momenta", book_keeper.extremal_triplet_momenta},
        {"extremal_charge_momenta", book_keeper.extremal_charge_momenta},
        {"extremal_spin_momenta", book_keeper.extremal_spin_momenta},
        {"extracted_channels", std::deque<ExtractionContainer>{ExtractionContainer(book_keeper.last_good_state)}}
    });
}

}  // namespace NickelCUT::flow::BookKeeper
