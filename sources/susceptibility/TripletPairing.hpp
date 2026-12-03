#pragma once

#include "ieom_base.hpp"

namespace NickelCUT::susceptibility {

class TripletPairing : public ieom_base {
public:
    TripletPairing(const FlowContainer& _flow_result, const Model& model);
    TripletPairing(const ieom_base* const other_instance);

    void fill_chi_matrix(const momentum& x) final;
    void fill_U_matrix(const momentum& x) final;

    // Returns normalized (p_x, p_y) form factors using relative momentum k + transfer / 2.
    std::array<Vector, 2> pwave_states(const momentum& transfer) const;
    std::tuple<double, Vector, momentum> get_extremal_information() const noexcept final;

protected:
    void update_basis(const momentum& x) final;

private:
    static std::vector<momentum> reduced_basis(const momentum& x);
};

}  // namespace NickelCUT::susceptibility
