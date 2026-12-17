#include "../sources/commute/commutator_of_cut.hpp"

#include <mrock/symbolic_operators/Commutation>
#include <mrock/symbolic_operators/ExpectationValues>

#include <iostream>
#include <vector>

using namespace mrock::symbolic_operators;

const Momentum base_k = Momentum('k');
const Momentum base_x = Momentum('x');

const Operator c_k = Operator{base_k, Index::SpinUp, false};
const Operator c_minus_k = Operator{-base_k, Index::SpinDown, false};
const Operator c_k_dagger = Operator{base_k, Index::SpinUp, true};
const Operator c_minus_k_dagger = Operator{-base_k, Index::SpinDown, true};

std::vector<TermCollector> get_basis_operators() {
    std::vector<TermCollector> ret = {
        // 0: f^+
        TermCollector({Term(1, std::vector<Operator>({c_k_dagger, c_minus_k_dagger}))}),
        // 1: triplet-f
        TermCollector({Term(1, std::vector<Operator>({c_k_dagger, Operator{-base_k, Index::SpinUp, true}}))}),
        // 2/3: n_up +/- down
        TermCollector({Term(1, std::vector<Operator>({c_k_dagger, c_k})),
                       Term(1, std::vector<Operator>({c_minus_k_dagger.with_momentum(Momentum('k', -1)),
                                                      c_minus_k.with_momentum(Momentum('k', -1))}))}),
        TermCollector({Term(1, std::vector<Operator>({c_k_dagger, c_k})),
                       Term(-1, std::vector<Operator>({c_minus_k_dagger.with_momentum(Momentum('k', -1)),
                                                       c_minus_k.with_momentum(Momentum('k', -1))}))})};

    for (auto& _v : ret) {
        for (auto& v : _v) {
            if (v.operators.front().is_daggered) {
                v.operators.front().momentum += Momentum('x');
            } else {
                v.operators.front().momentum += Momentum('x', -1);
            }
        }
    }
    return ret;
}

void carry_out_spin_summations(WickTermCollector& terms) {
    const std::size_t size = terms.size();
    for (std::size_t i = 0U; i < size; ++i) {
        if (terms[i].sums.spins.empty())
            continue;
        if (terms[i].sums.spins.size() > 1U)
            throw std::invalid_argument("Expected no more than 1 spin summation!");

        terms[i].sums.spins.clear();
        terms.push_back(terms[i]);

        terms[i].replace_each_index(Index::Sigma, Index::SpinDown);
        terms.back().replace_each_index(Index::Sigma, Index::SpinUp);
    }

    for (auto& term : terms) {
        IndexWrapper& coeff_indices = term.coefficients.front().indices;
        if (coeff_indices.size() != 2U)
            continue;

        if (coeff_indices[0] == coeff_indices[1]) {
            coeff_indices.clear();
            coeff_indices.push_back(Index::Parallel);
        } else {
            coeff_indices.clear();
            coeff_indices.push_back(Index::AntiParallel);
        }

        term.coefficients.front().custom_symmetry = std::nullopt;
    }
}

void help_not_summed(WickTermCollector& terms) {
    for (auto& term : terms) {
        if (term.coefficients.empty())
            continue;
        Coefficient& coeff = term.coefficients.front();
        if (coeff.momenta.size() != 3U)
            continue;
        if (coeff.momenta.front() == Momentum('l') || coeff.momenta.front() == Momentum('k', -1)) {
            coeff.use_symmetric_interaction_exchange();
            coeff.use_symmetric_interaction_inversion();
        }
    }
}

int main(int, char**) {
    const auto H = NickelCUT::commute::get_Hamiltonian();
    const auto wick_templates = NickelCUT::commute::get_wick_templates();
    const auto symmetries = NickelCUT::commute::get_symmetries();

    const std::vector<TermCollector> basis = get_basis_operators();
    std::vector<TermCollector> basis_daggered(basis);

    std::cout << "The operator basis is\n\\begin{align*}\n\t B =";
    for (auto& t : basis_daggered) {
        t.hermitian_conjugate();
        t.rename_momenta('k', 'l');
        std::cout << t << "\\\\\n";
    }
    std::cout << "\\end{align*}\n" << std::endl;

    std::cout << "\\begin{align*}\n\t H =" << H << "\\end{align*}\n" << std::endl;

    for (std::size_t i = 0U; i < basis.size(); ++i) {
        TermCollector commute_with_H = commutator(H, basis[i]);
        commute_with_H.clean_up();
        // std::cout << "\\begin{align*}\n\t [H, " << basis[i] << "] = " << commute_with_H << "\\end{align*}" <<
        // std::endl;

        for (std::size_t j = 0U; j < basis.size(); ++j) {
            std::cout << "\\subsection{" << i << "." << j << "}" << std::endl;
            TermCollector terms = commutator(basis_daggered[j], commute_with_H);
            terms.clean_up();

            WickTermCollector wicks = wicks_theorem(terms, wick_templates);
            wicks.clean_up(symmetries);
            carry_out_spin_summations(wicks);
            help_not_summed(wicks);
            wicks.clean_up(symmetries);

            std::cout << "\\begin{align*}\n\t\\langle [ " << basis_daggered[j].to_string_without_prefactor() << ", [H, "
                      << basis[i].to_string_without_prefactor() << " ]] \\rangle =" << wicks << "\\end{align*}"
                      << std::endl;

            terms.clear();
            wicks.clear();
            terms = commutator(basis_daggered[j], basis[i]);
            terms.clean_up();
            wicks = wicks_theorem(terms, wick_templates);
            wicks.clean_up(symmetries);

            std::cout << "\\begin{align*}\n\t[ " << basis_daggered[j].to_string_without_prefactor() << ", "
                      << basis[i].to_string_without_prefactor() << " ] =" << wicks << "\\end{align*}" << std::endl;
        }
    }

    return 0;
}