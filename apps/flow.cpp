#include "../sources/data_file_names.hpp"
#include "../sources/flow/ExtractionContainer.hpp"
#include "../sources/flow/FlowEquation.hpp"
#include "../sources/flow/FlowExceptions.hpp"
#include "../sources/flow/numerical_setup.hpp"
#include "../sources/serialization/ExtractionContainer.hpp"
#include "../sources/serialization/FlowContainer.hpp"
#include "../sources/shared/FlowContainer.hpp"
#include "../sources/shared/Model.hpp"

// #define DENSE_BOOK_KEEPING
#ifdef DENSE_BOOK_KEEPING
#include "../sources/flow/BookKeeper/Dense.hpp"
typedef NickelCUT::flow::BookKeeper::Dense _book_keeper;
#else
#define IEOM_BOOK_KEEPING
#ifdef IEOM_BOOK_KEEPING
#include "../sources/flow/BookKeeper/Susceptibility.hpp"
typedef NickelCUT::flow::BookKeeper::Susceptibility _book_keeper;
#else
#include "../sources/flow/BookKeeper/Sparse.hpp"
typedef NickelCUT::flow::BookKeeper::Sparse _book_keeper;
#endif
#endif

#include <mrock/utility/InputFileReader.hpp>
#include <mrock/utility/OutputConvenience.hpp>
#include <nlohmann/json.hpp>

#include <filesystem>
#include <iostream>

#ifndef OUTPUT_DATA_DIR
#define OUTPUT_DATA_DIR "../../data/nickel_cut/"
#endif

using namespace NickelCUT;
using namespace NickelCUT::flow;

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Not enough arguments provided to " << argv[0] << "\nUsage: " << argv[0] << "<configfile>"
                  << std::endl;
        return 1;
    }
    mrock::utility::InputFileReader input(argv[1]);

    Model model(input);
    const double l_final = 1. / finite_size_energy_gap(model);
    std::cout << "Trying to reach l=" << l_final << std::endl;
    FlowContainer flow_state(model);

    const std::string output_dir =
        std::string(OUTPUT_DATA_DIR) +
        (std::string(OUTPUT_DATA_DIR).back() == '/' ? "" : "/")  // ensures that OUTPUT_DATA_DIR ends in "/"
        + input.getString("output_dir") + "/" + model.data_dir_name();
    const std::string binary_ouput_dir =
        std::string(OUTPUT_DATA_DIR) +
        (std::string(OUTPUT_DATA_DIR).back() == '/' ? "" : "/")  // ensures that OUTPUT_DATA_DIR ends in "/"
        + input.getString("output_dir") + "/" + "binaries/" + model.data_dir_name();

    std::filesystem::create_directories(output_dir);
    std::filesystem::create_directories(binary_ouput_dir);

    FlowEquation flow_equation;
    _book_keeper book_keeper(flow_state, flow_equation, flow_state.band_width(), target_dl(l_final),
                             input.getInt("max_runtime")
#ifdef IEOM_BOOK_KEEPING
                                 ,
                             model
#endif
    );

    // Default end_reason
    std::string end_reason = "We reached l_final.";
    double actual_l_final = 0.;
    try {
        boost::numeric::odeint::integrate_adaptive(
            boost::numeric::odeint::make_controlled<boost_stepper>(abs_error, rel_error), flow_equation, flow_state,
            0.0, l_final, dl(model.U_0), boost::ref(book_keeper));
        actual_l_final = l_final;
    } catch (ControlledFlowInterruption& e) {
        actual_l_final = e.get_end_time();
        end_reason = e.what();
        std::cout << end_reason << "\nSaving current state..." << std::endl;
    }

    book_keeper.print_final(flow_state, actual_l_final);

    nlohmann::json j_metadata = model.generate_meta_data_json();
    j_metadata.update(nlohmann::json{{"end_reason", end_reason}});

    nlohmann::json j_flow_data = book_keeper;
    j_flow_data.update(j_metadata);
    nlohmann::json j_final_flow_state = book_keeper.get_last_good_state();
    j_final_flow_state.update(j_metadata);

#ifdef DENSE_BOOK_KEEPING
    mrock::utility::save_string(j_flow_data.dump(4), output_dir + data_file_names::DENSE_FLOW_STEPS);
#else
    mrock::utility::save_string(j_flow_data.dump(4), output_dir + data_file_names::FLOW_STEPS);
#endif

    // These files are very large. We save only the serialized binary versions.
    // If required, we can convert them to jsons afterward still.
    // mrock::utility::save_string(j_final_flow_state.dump(4), output_dir + data_file_names::FINAL_FLOW_STATE_JSON);

    serialize_flow_state(book_keeper.get_last_good_state(), binary_ouput_dir, data_file_names::FINAL_FLOW_STATE_BIN);
    serialize_extracted_channels(ExtractionContainer(book_keeper.get_last_good_state()), binary_ouput_dir,
                                 data_file_names::FINAL_EXTRACTED_CHANNELS);

    return 0;
}