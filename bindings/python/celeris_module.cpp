// Python bindings for the CELERIS engine (celeris_core), via pybind11.
//
// Goal: let the metasurface/CREOL community drive the SAME validated C++ engine
// the GUI and CLI use, from a notebook -- `import celeris`, build a material,
// sweep a pillar library, design a focusing metalens, analyze the focus, and get
// PSF/efficiency maps back as numpy arrays for matplotlib. No physics lives here:
// this file is a thin, faithful surface over the public headers in src/celeris.
//
// The module is named `_celeris` (the compiled extension); the `celeris` Python
// package (python/celeris/__init__.py) re-exports it with a friendlier surface.

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>       // std::vector <-> list
#include <pybind11/complex.h>   // std::complex<double> <-> complex
#include <pybind11/numpy.h>     // py::array_t for the 2D maps

#include "celeris/core.hpp"
#include "celeris/materials/material.hpp"
#include "celeris/materials/database.hpp"
#include "celeris/rcwa/grating1d.hpp"
#include "celeris/rcwa/rcwa1d.hpp"
#include "celeris/rcwa/rcwa2d.hpp"
#include "celeris/design/metalens.hpp"
#include "celeris/design/phase_profile.hpp"
#include "celeris/design/pb_metalens.hpp"
#include "celeris/design/achromatic.hpp"
#include "celeris/design/pb_achromatic.hpp"
#include "celeris/analysis/focal.hpp"

#include <stdexcept>

namespace py = pybind11;
using namespace celeris;

// Copy a row-major n_rows x n_cols vector into a freshly-owned numpy 2D array.
static py::array_t<double> to_2d_array(const std::vector<double>& v, int n_rows,
                                       int n_cols) {
    py::array_t<double> a({n_rows, n_cols});
    std::copy(v.begin(), v.end(), a.mutable_data());
    return a;
}

// Flatten a square 2D numpy array (row-major) into a vector<double>, returning the
// side length n. Used to load a freeform phase map from numpy.
static std::vector<double> from_square_2d(const py::array_t<double>& arr, int& n) {
    auto buf = py::array_t<double, py::array::c_style | py::array::forcecast>(arr);
    if (buf.ndim() != 2 || buf.shape(0) != buf.shape(1))
        throw std::runtime_error("freeform phase map must be a square 2D array");
    n = static_cast<int>(buf.shape(0));
    const double* p = buf.data();
    return std::vector<double>(p, p + static_cast<size_t>(n) * n);
}

PYBIND11_MODULE(_celeris, m) {
    m.doc() = "CELERIS — GPU-ready metalens / metasurface design via rigorous "
              "coupled-wave analysis. Bindings over the validated C++ engine.";

    // ---- enums -------------------------------------------------------------
    py::enum_<Pol>(m, "Pol", "Polarization relative to the plane of incidence.")
        .value("TE", Pol::TE, "s-polarization (E perpendicular to plane of incidence)")
        .value("TM", Pol::TM, "p-polarization (E in the plane of incidence)");

    py::enum_<MetaShape>(m, "MetaShape", "Meta-atom cross-section shape.")
        .value("Rectangle", MetaShape::Rectangle)
        .value("Ellipse", MetaShape::Ellipse)
        .value("Cross", MetaShape::Cross)
        .value("Ring", MetaShape::Ring);

    py::enum_<PhaseProfileKind>(m, "PhaseProfileKind",
        "Target wavefront phi(x,y) a metasurface imprints.")
        .value("Focusing", PhaseProfileKind::Focusing, "hyperbolic lens -> focal spot")
        .value("Quadratic", PhaseProfileKind::Quadratic,
               "parabolic lens -> wide-FOV focus (with an offset aperture stop)")
        .value("Vortex", PhaseProfileKind::Vortex, "OAM plate -> donut / OAM beam")
        .value("Deflector", PhaseProfileKind::Deflector, "blazed grating -> tilted beam")
        .value("Axicon", PhaseProfileKind::Axicon, "conical phase -> Bessel / line focus")
        .value("Freeform", PhaseProfileKind::Freeform,
               "arbitrary loaded phi(x,y) map (hologram / CGH), bilinearly sampled");

    // ---- Material ----------------------------------------------------------
    py::class_<Material>(m, "Material",
        "Optical material: complex refractive index n+ik as a function of vacuum "
        "wavelength (microns). Construct via the constant/sellmeier/tabulated "
        "factories.")
        .def_static("constant", &Material::constant, py::arg("n"),
                    py::arg("name") = "constant",
                    "Non-dispersive material with a fixed complex index (use a "
                    "Python complex like 2.4+0.01j to add loss).")
        .def_static("sellmeier", &Material::sellmeier, py::arg("bc_terms"),
                    py::arg("name") = "sellmeier",
                    "Sellmeier dispersion (lossless): n^2 = 1 + sum_i B_i*l^2/(l^2-C_i), "
                    "l in microns. bc_terms is a list of [B_i, C_i] pairs.")
        .def_static("tabulated", &Material::tabulated, py::arg("wavelength_um"),
                    py::arg("n"), py::arg("k"), py::arg("name") = "tabulated",
                    "Tabulated n,k vs wavelength (microns, strictly ascending), "
                    "linearly interpolated; out-of-range queries clamp.")
        .def("index", &Material::index, py::arg("wavelength_um"),
             "Complex refractive index n+ik at the given wavelength (microns).")
        .def("permittivity", &Material::permittivity, py::arg("wavelength_um"),
             "Relative permittivity eps = n^2 at the given wavelength (microns).")
        .def_property_readonly("name", &Material::name, "Label used in reports and repr().")
        .def("__repr__", [](const Material& mat) {
            return "<celeris.Material '" + mat.name() + "'>";
        });

    // Built-in materials (exact, published dispersion models). Returned by value
    // (Material is value-semantic / copyable), so callers own a stable copy.
    auto mats = m.def_submodule("materials", "Built-in published materials.");
    mats.def("air", [] { return materials::air(); }, "n = 1 exactly.");
    mats.def("bk7", [] { return materials::bk7(); }, "Schott N-BK7 (Sellmeier).");
    mats.def("fused_silica", [] { return materials::fused_silica(); },
             "Fused silica SiO2 (Malitson 1965).");
    mats.def("silicon_nitride", [] { return materials::silicon_nitride(); },
             "Si3N4 LPCVD (Luke 2015).");
    mats.def("sapphire", [] { return materials::sapphire(); },
             "Sapphire Al2O3, ordinary ray (Malitson-Dodge 1972 Sellmeier).");
    mats.def("gallium_nitride", [] { return materials::gallium_nitride(); },
             "alpha-GaN, ordinary ray (Barker-Ilegems 1973).");

    py::class_<materials::MaterialInfo>(mats, "MaterialInfo",
        "Metadata for one material registry entry.")
        .def_readonly("name", &materials::MaterialInfo::name,
                      "canonical lookup key, e.g. 'au', 'c-si', 'sio2'")
        .def_readonly("description", &materials::MaterialInfo::description,
                      "human label + literature source")
        .def_readonly("tabulated", &materials::MaterialInfo::tabulated,
                      "True = real n,k from a data file (may be lossy)")
        .def_readonly("lambda_min_um", &materials::MaterialInfo::lambda_min_um,
                      "validity range start [um] (0 with lambda_max_um 0 = broadband analytic)")
        .def_readonly("lambda_max_um", &materials::MaterialInfo::lambda_max_um,
                      "validity range end [um]")
        .def_readonly("data_file", &materials::MaterialInfo::data_file,
                      "basename of the CSV (tabulated only), else ''")
        .def_readonly("available", &materials::MaterialInfo::available,
                      "tabulated: the data file was found on disk")
        .def("__repr__", [](const materials::MaterialInfo& i) {
            return "<celeris.materials.MaterialInfo '" + i.name + "'>";
        });
    mats.def("catalog", &materials::catalog,
             "Every material the registry knows (canonical names, no aliases), with "
             "metadata.");
    mats.def("by_name", &materials::by_name, py::arg("name"),
             "Resolve a material by canonical name or alias (case-insensitive, '-' == "
             "'_'), e.g. 'tio2', 'a-si', 'gan'. Tabulated materials (real n,k) load from "
             "data/ via find_data_file; set CELERIS_DATA_DIR if the package is used "
             "outside the repo. Tabulated n,k CLAMP outside the table. Raises "
             "RuntimeError on an unknown name or a missing data file.");
    mats.def("find_data_file", &materials::find_data_file, py::arg("basename"),
             "Locate a data/ file by basename (searches CELERIS_DATA_DIR, ./data, "
             "../data, ...). Returns the path, or '' if not found.");

    // ---- 1D RCWA -----------------------------------------------------------
    py::class_<BinaryGrating1D>(m, "BinaryGrating1D",
        "A 1D binary (lamellar) grating layer: a ridge of width fill*period in a "
        "groove, periodic in x.")
        .def(py::init([](Material ridge, Material groove, double period_um,
                         double fill, double thickness_um) {
                 return BinaryGrating1D{std::move(ridge), std::move(groove),
                                        period_um, fill, thickness_um};
             }),
             py::arg("ridge"), py::arg("groove"), py::arg("period_um"),
             py::arg("fill"), py::arg("thickness_um"),
             "Ridge and groove materials, period (microns), ridge fill fraction "
             "and thickness (microns).")
        .def_readwrite("ridge", &BinaryGrating1D::ridge, "Ridge (high-index) material.")
        .def_readwrite("groove", &BinaryGrating1D::groove, "Material filling the rest of the period.")
        .def_readwrite("period_um", &BinaryGrating1D::period_um, "Grating period (microns).")
        .def_readwrite("fill", &BinaryGrating1D::fill, "Ridge width as a fraction of the period, 0..1.")
        .def_readwrite("thickness_um", &BinaryGrating1D::thickness_um, "Layer thickness along z (microns).");

    py::class_<Segment1D>(m, "Segment1D",
        "One ridge segment of a multi-segment (supercell) 1D layer; center and "
        "width are fractions of the period, which spans [-0.5, 0.5).")
        .def(py::init([](double center, double width) { return Segment1D{center, width}; }),
             py::arg("center"), py::arg("width"),
             "Segment center and width as fractions of the period.")
        .def_readwrite("center", &Segment1D::center, "Segment center (fraction of the period).")
        .def_readwrite("width", &Segment1D::width, "Segment width (fraction of the period).");

    py::class_<GratingLayer1D>(m, "GratingLayer1D",
        "One layer of a 1D multilayer stack (shares the stack's period).")
        .def(py::init([](Material ridge, Material groove, double fill,
                         double thickness_um, std::vector<Segment1D> segments) {
                 return GratingLayer1D{std::move(ridge), std::move(groove), fill,
                                       thickness_um, std::move(segments)};
             }),
             py::arg("ridge"), py::arg("groove"), py::arg("fill"),
             py::arg("thickness_um"), py::arg("segments") = std::vector<Segment1D>{},
             "Ridge and groove materials, ridge fill fraction and thickness "
             "(microns). The period comes from the stack. Optional `segments` "
             "(list of Segment1D) replace the single centered ridge: ridge "
             "material over each segment, groove elsewhere (a supercell).")
        .def_static("homogeneous", &GratingLayer1D::homogeneous, py::arg("material"),
                    py::arg("thickness_um"), "A uniform (unpatterned) layer.")
        .def_readwrite("ridge", &GratingLayer1D::ridge, "Ridge (high-index) material.")
        .def_readwrite("groove", &GratingLayer1D::groove, "Material filling the rest of the period.")
        .def_readwrite("fill", &GratingLayer1D::fill, "Ridge width as a fraction of the period, 0..1.")
        .def_readwrite("thickness_um", &GratingLayer1D::thickness_um, "Layer thickness (microns).")
        .def_readwrite("segments", &GratingLayer1D::segments,
                       "Ridge segments (list of Segment1D); empty = one centered ridge of width fill.");

    py::class_<Rcwa1DStack>(m, "Rcwa1DStack",
        "A 1D multilayer stack: a shared period and an ordered list of layers "
        "(top/incident side first).")
        .def(py::init([](double period_um, std::vector<GratingLayer1D> layers) {
                 return Rcwa1DStack{period_um, std::move(layers)};
             }),
             py::arg("period_um"), py::arg("layers"),
             "Shared period (microns) and a list of GratingLayer1D, top first.")
        .def_readwrite("period_um", &Rcwa1DStack::period_um, "Period shared by every layer (microns).")
        .def_readwrite("layers", &Rcwa1DStack::layers, "List of GratingLayer1D, top (incident side) to bottom.");

    py::class_<Rcwa1DResult>(m, "Rcwa1DResult",
        "Per-order 1D diffraction efficiencies.")
        .def_readonly("orders", &Rcwa1DResult::orders, "Diffraction order index m of each entry in de_r and de_t.")
        .def_readonly("de_r", &Rcwa1DResult::de_r, "reflected DE per order")
        .def_readonly("de_t", &Rcwa1DResult::de_t, "transmitted DE per order")
        .def_readonly("sum_de", &Rcwa1DResult::sum_de, "R+T (==1 if lossless)")
        .def_readonly("r_amp", &Rcwa1DResult::r_amp,
                      "Complex reflected amplitude per order (E_y for TE, H_y for TM).")
        .def_readonly("t_amp", &Rcwa1DResult::t_amp,
                      "Complex transmitted amplitude per order (E_y for TE, H_y for TM), "
                      "referenced at the bottom interface.");

    m.def("solve_rcwa_1d",
          py::overload_cast<const Material&, const BinaryGrating1D&, const Material&,
                            double, double, int, Pol>(&solve_rcwa_1d),
          py::arg("incident"), py::arg("grating"), py::arg("substrate"),
          py::arg("wavelength_um"), py::arg("theta0_rad"), py::arg("n_harmonics"),
          py::arg("pol"), "Solve a single 1D binary grating layer.");
    m.def("solve_rcwa_1d",
          py::overload_cast<const Material&, const Rcwa1DStack&, const Material&,
                            double, double, int, Pol>(&solve_rcwa_1d),
          py::arg("incident"), py::arg("stack"), py::arg("substrate"),
          py::arg("wavelength_um"), py::arg("theta0_rad"), py::arg("n_harmonics"),
          py::arg("pol"), "Solve a 1D multilayer stack (S-matrix recursion).");

    // ---- 2D RCWA -----------------------------------------------------------
    py::class_<RectCell2D>(m, "RectCell2D",
        "One biperiodic layer: a pillar (shape inside the fill_x x fill_y box) of "
        "`pillar` material embedded in `background`.")
        .def(py::init([](Material pillar, Material background, double fill_x,
                         double fill_y, double thickness_um, MetaShape shape,
                         double shape_param) {
                 return RectCell2D{std::move(pillar), std::move(background), fill_x,
                                   fill_y, thickness_um, shape, shape_param};
             }),
             py::arg("pillar"), py::arg("background"), py::arg("fill_x"),
             py::arg("fill_y"), py::arg("thickness_um"),
             py::arg("shape") = MetaShape::Rectangle, py::arg("shape_param") = 0.5,
             "Pillar and background materials, fills in x and y (fractions of "
             "the periods), thickness (microns), and the cross-section shape.")
        .def_static("homogeneous", &RectCell2D::homogeneous, py::arg("material"),
                    py::arg("thickness_um"),
                    "A uniform (unpatterned) layer of one material.")
        .def_readwrite("pillar", &RectCell2D::pillar, "Pillar (meta-atom) material.")
        .def_readwrite("background", &RectCell2D::background, "Surrounding material.")
        .def_readwrite("fill_x", &RectCell2D::fill_x, "Pillar extent in x as a fraction of period_x, 0..1.")
        .def_readwrite("fill_y", &RectCell2D::fill_y, "Pillar extent in y as a fraction of period_y, 0..1.")
        .def_readwrite("thickness_um", &RectCell2D::thickness_um, "Layer thickness (microns).")
        .def_readwrite("shape", &RectCell2D::shape, "Cross-section shape (MetaShape).")
        .def_readwrite("shape_param", &RectCell2D::shape_param, "Shape parameter: Cross = arm width / fill; Ring = inner / outer radius.");

    py::class_<Rcwa2DStack>(m, "Rcwa2DStack",
        "A biperiodic stack: periods in x and y, plus an ordered list of layers.")
        .def(py::init([](double period_x_um, double period_y_um,
                         std::vector<RectCell2D> layers) {
                 return Rcwa2DStack{period_x_um, period_y_um, std::move(layers)};
             }),
             py::arg("period_x_um"), py::arg("period_y_um"), py::arg("layers"),
             "Periods in x and y (microns) and a list of RectCell2D, top first.")
        .def_readwrite("period_x_um", &Rcwa2DStack::period_x_um, "Period in x (microns).")
        .def_readwrite("period_y_um", &Rcwa2DStack::period_y_um, "Period in y (microns).")
        .def_readwrite("layers", &Rcwa2DStack::layers, "List of RectCell2D, top (incident side) to bottom.");

    py::class_<Rcwa2DResult>(m, "Rcwa2DResult", "2D RCWA efficiencies + order-0 amplitudes.")
        .def_readonly("R", &Rcwa2DResult::R, "Total reflected efficiency, all orders.")
        .def_readonly("T", &Rcwa2DResult::T, "Total transmitted efficiency, all orders.")
        .def_readonly("sum_de", &Rcwa2DResult::sum_de, "R + T (equals 1 for a lossless stack).")
        .def_readonly("de_t0", &Rcwa2DResult::de_t0, "zeroth-order transmitted DE")
        .def_readonly("de_r0", &Rcwa2DResult::de_r0, "Zeroth-order reflected efficiency.")
        .def_readonly("tx0", &Rcwa2DResult::tx0, "complex order-0 transmitted Ex")
        .def_readonly("ty0", &Rcwa2DResult::ty0, "complex order-0 transmitted Ey");

    // Wrap in a lambda that omits the optional std::vector<OrderEfficiency>* out-param
    // (an in-place output vector, not meaningful in a Python signature). Binding
    // &solve_rcwa_2d directly would need 11 py::arg annotations for its 11 C++ params;
    // this keeps the clean 10-argument Python API and passes nullptr for the out-param.
    m.def("solve_rcwa_2d",
          [](const Material& incident, const Rcwa2DStack& stack,
             const Material& substrate, double wavelength_um, double theta_rad,
             double phi_rad, cdouble Ex0, cdouble Ey0, int Mx, int My) {
              return solve_rcwa_2d(incident, stack, substrate, wavelength_um,
                                   theta_rad, phi_rad, Ex0, Ey0, Mx, My);
          },
          py::arg("incident"), py::arg("stack"),
          py::arg("substrate"), py::arg("wavelength_um"), py::arg("theta_rad"),
          py::arg("phi_rad"), py::arg("Ex0"), py::arg("Ey0"), py::arg("Mx"),
          py::arg("My"),
          "Solve a biperiodic stack. (Ex0, Ey0) is the tangential incident E at "
          "order 0, exact at any angle; tx0/ty0 are the transmitted tangential "
          "Ex/Ey, so inputs (1,0) and (0,1) give the Jones-matrix columns. R and T "
          "are per unit incident power. Mx/My are the harmonic half-counts per "
          "direction.");

    // ---- design ------------------------------------------------------------
    py::class_<UnitCellLibrary>(m, "UnitCellLibrary",
        "Phase library: the complex transmission (phase + |t|) vs pillar fill for "
        "one fab process (period/wavelength/height).")
        .def_readonly("period_um", &UnitCellLibrary::period_um, "Lattice period (microns).")
        .def_readonly("wavelength_um", &UnitCellLibrary::wavelength_um, "Design wavelength (microns).")
        .def_readonly("thickness_um", &UnitCellLibrary::thickness_um, "Pillar height (microns).")
        .def_readonly("fill", &UnitCellLibrary::fill, "Sampled pillar size fractions.")
        .def_readonly("phase", &UnitCellLibrary::phase, "transmission phase (rad)")
        .def_readonly("amplitude", &UnitCellLibrary::amplitude, "|t| of order 0")
        .def("phase_span", &UnitCellLibrary::phase_span,
             "Max minus min of the wrapped phases (rad). Only meaningful when the "
             "phase does not wrap across +/-pi; use coverage() otherwise.")
        .def("coverage", &UnitCellLibrary::coverage,
             "Effective phase coverage (rad) = 2*pi minus the largest gap on the circle.")
        .def("lookup", &UnitCellLibrary::lookup, py::arg("target_phase_rad"),
             "Index of the sample whose phase best matches the target (rad), "
             "compared on the circle.")
        .def("lookup_weighted", &UnitCellLibrary::lookup_weighted,
             py::arg("target_phase_rad"), py::arg("amplitude_weight"),
             "Like lookup(), but minimizes phase_error^2 + "
             "amplitude_weight * (1 - |t|)^2. Weight 0 gives lookup().")
        .def("transmission_for_fill", &UnitCellLibrary::transmission_for_fill,
             py::arg("fill"),
             "Complex transmission |t| exp(i phi) of the sampled pillar nearest `fill`.");

    m.def("build_unit_cell_library", &build_unit_cell_library, py::arg("pillar"),
          py::arg("background"), py::arg("incident"), py::arg("substrate"),
          py::arg("period_um"), py::arg("wavelength_um"), py::arg("thickness_um"),
          py::arg("fill_min"), py::arg("fill_max"), py::arg("n_samples"),
          py::arg("M"), py::arg("shape") = MetaShape::Rectangle,
          py::arg("shape_param") = 0.5,
          "Sweep a pillar's fill and tabulate complex transmission (one 2D RCWA "
          "solve per sample, normal incidence, x-polarized).");

    py::class_<HeightSweepEntry>(m, "HeightSweepEntry",
        "One pillar height tried by optimize_height_for_2pi: coverage and transmittance.")
        .def_readonly("thickness_um", &HeightSweepEntry::thickness_um, "Pillar height (microns).")
        .def_readonly("coverage_deg", &HeightSweepEntry::coverage_deg, "Effective phase coverage: 360 deg minus the largest gap.")
        .def_readonly("mean_transmittance", &HeightSweepEntry::mean_transmittance, "Mean |t|^2 across the fill sweep.");

    py::class_<HeightOptResult>(m, "HeightOptResult",
        "Result of the full-2pi pillar-height search.")
        .def_readonly("best_thickness_um", &HeightOptResult::best_thickness_um, "Winning pillar height (microns).")
        .def_readonly("coverage_deg", &HeightOptResult::coverage_deg, "Phase coverage at the winning height (deg).")
        .def_readonly("mean_transmittance", &HeightOptResult::mean_transmittance, "Mean |t|^2 at the winning height.")
        .def_readonly("reached_target", &HeightOptResult::reached_target, "True if the winning height cleared coverage_target_deg.")
        .def_readonly("coverage_target_deg", &HeightOptResult::coverage_target_deg, "The requested coverage target (deg).")
        .def_readonly("sweep", &HeightOptResult::sweep, "List of HeightSweepEntry, one per height tried.")
        .def_readonly("best_library", &HeightOptResult::best_library, "UnitCellLibrary at the winning height, ready for design_metalens().");

    m.def("optimize_height_for_2pi", &optimize_height_for_2pi, py::arg("pillar"),
          py::arg("background"), py::arg("incident"), py::arg("substrate"),
          py::arg("period_um"), py::arg("wavelength_um"), py::arg("thick_lo"),
          py::arg("thick_hi"), py::arg("n_heights"), py::arg("fill_min"),
          py::arg("fill_max"), py::arg("fill_samples"), py::arg("M"),
          py::arg("coverage_target_deg") = 330.0,
          py::arg("shape") = MetaShape::Rectangle, py::arg("shape_param") = 0.5,
          "Sweep pillar height for full-2pi coverage; pick the height clearing the "
          "coverage target at the highest transmittance. Returns the winning library too.");

    py::class_<MetalensDesign>(m, "MetalensDesign", "A fabricable pillar map + fidelity.")
        .def_readonly("n_cells", &MetalensDesign::n_cells, "Cells across the square aperture, round(D / period).")
        .def_readonly("period_um", &MetalensDesign::period_um, "Lattice period (microns).")
        .def_readonly("rms_phase_error_deg", &MetalensDesign::rms_phase_error_deg, "RMS realized-vs-target phase error (deg).")
        .def_readonly("mean_amplitude", &MetalensDesign::mean_amplitude, "Mean |t| of the chosen pillars (efficiency proxy).")
        .def_property_readonly("fill_map",
            [](const MetalensDesign& d) {
                return to_2d_array(d.fill_map, d.n_cells, d.n_cells);
            },
            "n_cells x n_cells numpy array of pillar fills (row-major).");

    m.def("design_metalens",
          py::overload_cast<const UnitCellLibrary&, double, double, double>(
              &design_metalens),
          py::arg("lib"), py::arg("focal_length_um"), py::arg("diameter_um"),
          py::arg("amplitude_weight") = 0.25,
          "Design a hyperbolic focusing metalens from a library: at each lattice "
          "site pick the pillar whose phase best matches the ideal profile.");

    // ---- phase profiles (shared by both design paths) ----------------------
    py::class_<PhaseProfile>(m, "PhaseProfile",
        "Target phase profile phi(x,y) a metasurface imprints. The SAME profile "
        "drives both the propagation-phase (design_metalens) and geometric-phase "
        "(design_pb_metalens) paths. Use the static factories or set fields directly.")
        .def(py::init<>(), "A focusing profile with default parameters; set the "
             "fields or use a static factory.")
        .def_readwrite("kind", &PhaseProfile::kind, "Profile type (PhaseProfileKind).")
        .def_readwrite("focal_length_um", &PhaseProfile::focal_length_um,
                       "Focusing/Vortex: focal length (<=0 => pure OAM for Vortex).")
        .def_readwrite("topological_charge", &PhaseProfile::topological_charge,
                       "Vortex: OAM charge l (winds 2*pi*l around the axis).")
        .def_readwrite("deflect_deg", &PhaseProfile::deflect_deg,
                       "Deflector: beam deflection angle from normal.")
        .def_readwrite("deflect_azimuth_deg", &PhaseProfile::deflect_azimuth_deg,
                       "Deflector: in-plane direction of the deflection.")
        .def_readwrite("axicon_deg", &PhaseProfile::axicon_deg,
                       "Axicon: cone half-angle.")
        .def_readwrite("freeform_n", &PhaseProfile::freeform_n, "Freeform: grid size n of the n x n phase map.")
        .def_readwrite("freeform_extent_um", &PhaseProfile::freeform_extent_um,
                       "Freeform: full physical width the map spans (centered).")
        .def_property("freeform_phase",
            [](const PhaseProfile& p) {
                return to_2d_array(p.freeform_phase_rad, p.freeform_n, p.freeform_n);
            },
            [](PhaseProfile& p, const py::array_t<double>& arr) {
                int n = 0;
                p.freeform_phase_rad = from_square_2d(arr, n);
                p.freeform_n = n;
            },
            "Freeform: the n x n target phase grid (radians), as a numpy 2D array.")
        // -- factories mirroring the CLI --
        .def_static("focusing",
            [](double focal_length_um) {
                PhaseProfile p;
                p.kind = PhaseProfileKind::Focusing;
                p.focal_length_um = focal_length_um;
                return p;
            }, py::arg("focal_length_um"), "Hyperbolic focusing lens.")
        .def_static("quadratic",
            [](double focal_length_um) {
                PhaseProfile p;
                p.kind = PhaseProfileKind::Quadratic;
                p.focal_length_um = focal_length_um;
                return p;
            }, py::arg("focal_length_um"),
            "Parabolic (wide-FOV) lens phi=-k*r^2/(2f).")
        .def_static("vortex",
            [](int charge, double focal_length_um) {
                PhaseProfile p;
                p.kind = PhaseProfileKind::Vortex;
                p.topological_charge = charge;
                p.focal_length_um = focal_length_um;
                return p;
            }, py::arg("charge"), py::arg("focal_length_um") = 0.0,
            "OAM vortex of charge l (focal_length_um>0 => focused vortex / donut).")
        .def_static("deflector",
            [](double deflect_deg, double azimuth_deg) {
                PhaseProfile p;
                p.kind = PhaseProfileKind::Deflector;
                p.deflect_deg = deflect_deg;
                p.deflect_azimuth_deg = azimuth_deg;
                return p;
            }, py::arg("deflect_deg"), py::arg("azimuth_deg") = 0.0,
            "Blazed-grating beam deflector.")
        .def_static("axicon",
            [](double axicon_deg) {
                PhaseProfile p;
                p.kind = PhaseProfileKind::Axicon;
                p.axicon_deg = axicon_deg;
                return p;
            }, py::arg("axicon_deg"), "Conical (axicon) phase -> Bessel/line focus.")
        .def_static("freeform",
            [](const py::array_t<double>& phase_rad, double extent_um) {
                PhaseProfile p;
                p.kind = PhaseProfileKind::Freeform;
                int n = 0;
                p.freeform_phase_rad = from_square_2d(phase_rad, n);
                p.freeform_n = n;
                p.freeform_extent_um = extent_um;
                return p;
            }, py::arg("phase_rad"), py::arg("extent_um"),
            "Arbitrary loaded phi(x,y) (CGH/hologram) from a square numpy array "
            "(radians) spanning extent_um in x and y, bilinearly sampled.");

    m.def("phase_profile_value", &phase_profile_value, py::arg("profile"),
          py::arg("x"), py::arg("y"), py::arg("wavelength_um"),
          "Target phase phi(x,y) [rad] at a lattice point for the given profile.");

    m.def("load_freeform_phase", &load_freeform_phase, py::arg("path"),
          py::arg("extent_um"),
          "Load a freeform phase map from a whitespace text grid (radians, "
          "perfect-square count -> n x n) spanning extent_um, centered on origin.");

    m.def("design_metalens",
          py::overload_cast<const UnitCellLibrary&, const PhaseProfile&, double,
                            double>(&design_metalens),
          py::arg("lib"), py::arg("profile"), py::arg("diameter_um"),
          py::arg("amplitude_weight") = 0.25,
          "Design a metalens for an ARBITRARY phase profile on the propagation-phase "
          "path: at each site pick the library pillar whose phase best matches "
          "phi(x,y). Carries a finite residual phase error (discrete library).");

    // ---- focal analysis ----------------------------------------------------
    py::class_<FocalAnalysis>(m, "FocalAnalysis", "Standard focal-plane metrics.")
        .def_readonly("strehl", &FocalAnalysis::strehl,
                      "transmission-weighted Strehl (conservative; 1.0=perfect)")
        .def_readonly("phase_strehl", &FocalAnalysis::phase_strehl,
                      "phase-only Strehl (1.0=diffraction-limited wavefront)")
        .def_readonly("fwhm_um", &FocalAnalysis::fwhm_um, "Focal-spot full width at half maximum along the central row (microns).")
        .def_readonly("diffraction_limit_um", &FocalAnalysis::diffraction_limit_um, "lambda * f / D, for reference (microns).")
        .def_readonly("encircled_energy", &FocalAnalysis::encircled_energy, "Fraction of focal-window power inside the first Airy null (1.22 lambda f / D).");

    m.def("analyze_focus", &analyze_focus, py::arg("lens"), py::arg("lib"),
          py::arg("focal_length_um"), py::arg("wavelength_um"), py::arg("diameter_um"),
          "Propagate the design to focus and report Strehl/FWHM/encircled-energy.");

    py::class_<PsfMap>(m, "PsfMap",
        "Focal-plane intensity map (the PSF), n x n over +/- half_window_um.")
        .def_readonly("n", &PsfMap::n, "Samples per side.")
        .def_readonly("half_window_um", &PsfMap::half_window_um, "Half-width of the sampled window (microns).")
        .def_property_readonly("intensity",
            [](const PsfMap& p) { return to_2d_array(p.intensity, p.n, p.n); },
            "n x n numpy array of |E|^2 (row-major).");

    m.def("compute_psf", &compute_psf, py::arg("lens"), py::arg("lib"),
          py::arg("focal_length_um"), py::arg("wavelength_um"), py::arg("diameter_um"),
          py::arg("n"), py::arg("half_window_um"),
          "Full 2D PSF on an n x n window (GPU kernel when built with CUDA, else CPU).");

    // ---- Pancharatnam-Berry (geometric-phase) path -------------------------
    py::class_<JonesMatrix>(m, "JonesMatrix",
        "Zeroth-order 2x2 linear-basis Jones transmission matrix.")
        .def_readonly("xx", &JonesMatrix::xx, "x-in to x-out transmission.")
        .def_readonly("xy", &JonesMatrix::xy, "y-in to x-out transmission.")
        .def_readonly("yx", &JonesMatrix::yx, "x-in to y-out transmission.")
        .def_readonly("yy", &JonesMatrix::yy, "y-in to y-out transmission.");

    m.def("solve_jones", &solve_jones, py::arg("incident"), py::arg("stack"),
          py::arg("substrate"), py::arg("wavelength_um"), py::arg("M"),
          "Zeroth-order Jones matrix of a 2D cell at normal incidence (two RCWA solves).");

    py::class_<HwpAtom>(m, "HwpAtom",
        "The half-wave-plate meta-atom PB optics rotates per site (max spin-flip "
        "conversion). Ideal HWP: |t_x|=|t_y|=1, retardance=180 deg.")
        .def_readonly("fill_x", &HwpAtom::fill_x, "Pillar width in x (fraction of the period).")
        .def_readonly("fill_y", &HwpAtom::fill_y, "Pillar width in y (fraction of the period).")
        .def_readonly("thickness_um", &HwpAtom::thickness_um, "Pillar height (microns).")
        .def_readonly("t_x", &HwpAtom::t_x, "Co-polarized transmission for x-polarized light, at rotation 0.")
        .def_readonly("t_y", &HwpAtom::t_y, "Co-polarized transmission for y-polarized light, at rotation 0.")
        .def_readonly("retardance_deg", &HwpAtom::retardance_deg, "wrap(arg t_x - arg t_y) (deg); 180 for an ideal half-wave plate.")
        .def_readonly("conversion_efficiency", &HwpAtom::conversion_efficiency,
                      "|t_x - t_y|^2 / 4 (spin-flip, in [0,1])");

    m.def("find_hwp_atom", &find_hwp_atom, py::arg("pillar"), py::arg("background"),
          py::arg("incident"), py::arg("substrate"), py::arg("period_um"),
          py::arg("wavelength_um"), py::arg("thickness_um"), py::arg("fill_min"),
          py::arg("fill_max"), py::arg("n_samples"), py::arg("M"),
          "Search a (fill_x, fill_y) grid for the best HWP atom (max spin-flip "
          "conversion efficiency).");

    py::class_<PbVerifyPoint>(m, "PbVerifyPoint",
        "One RCWA-measured sample of the geometric-phase relation (RCP input).")
        .def_readonly("rotation_deg", &PbVerifyPoint::rotation_deg, "Atom rotation theta (deg).")
        .def_readonly("cross_phase_deg", &PbVerifyPoint::cross_phase_deg,
                      "phase of the spin-flipped output (tracks -2*theta)")
        .def_readonly("conversion_eff", &PbVerifyPoint::conversion_eff, "|cross amplitude|^2: the spin-flipped, focused part.")
        .def_readonly("copol_leakage", &PbVerifyPoint::copol_leakage, "|co-polarized amplitude|^2: same handedness, unfocused.");

    m.def("verify_pb_phase", &verify_pb_phase, py::arg("pillar"),
          py::arg("background"), py::arg("incident"), py::arg("substrate"),
          py::arg("period_um"), py::arg("wavelength_um"), py::arg("atom"),
          py::arg("rotations_rad"), py::arg("M"),
          "RCWA-verify the PB relation: solve the ROTATED atom at each angle and "
          "report the spin-flip phase/efficiency (the proof of the 2*theta map).");

    py::class_<PbMetalensDesign>(m, "PbMetalensDesign",
        "A PB metasurface: one HWP atom rotated per site (geometric phase is exact).")
        .def_readonly("n_cells", &PbMetalensDesign::n_cells, "Cells across the square aperture.")
        .def_readonly("period_um", &PbMetalensDesign::period_um, "Lattice period (microns).")
        .def_readonly("atom", &PbMetalensDesign::atom, "The HwpAtom placed (rotated) at every site.")
        .def_readonly("rms_phase_error_deg", &PbMetalensDesign::rms_phase_error_deg,
                      "~0: geometric phase is exact")
        .def_readonly("conversion_efficiency", &PbMetalensDesign::conversion_efficiency,
                      "spin-flip efficiency (focusing-efficiency cap)")
        .def_property_readonly("rotation_deg",
            [](const PbMetalensDesign& d) {
                std::vector<double> deg(d.rotation_rad.size());
                for (size_t i = 0; i < d.rotation_rad.size(); ++i)
                    deg[i] = d.rotation_rad[i] * 180.0 / 3.14159265358979323846;
                return to_2d_array(deg, d.n_cells, d.n_cells);
            },
            "n_cells x n_cells numpy array of per-site atom rotation (degrees).");

    m.def("design_pb_metalens",
          py::overload_cast<const HwpAtom&, double, double, const PhaseProfile&,
                            double, int>(&design_pb_metalens),
          py::arg("atom"), py::arg("period_um"), py::arg("wavelength_um"),
          py::arg("profile"), py::arg("diameter_um"), py::arg("handedness") = 1,
          "Design a PB metasurface for an ARBITRARY phase profile: a fixed HWP atom "
          "rotated per site so the cross-circular output carries phi(x,y). "
          "handedness=+1 for RCP illumination (cross phase = -2*theta), -1 for LCP.");

    m.def("design_pb_metalens",
          py::overload_cast<const HwpAtom&, double, double, double, double, int>(
              &design_pb_metalens),
          py::arg("atom"), py::arg("period_um"), py::arg("wavelength_um"),
          py::arg("focal_length_um"), py::arg("diameter_um"),
          py::arg("handedness") = 1,
          "Convenience overload: a PB focusing lens of the given focal length.");

    // ---- achromatic (broadband) design via dispersion engineering ----------
    // To focus a whole band at one plane, each site must match BOTH the base
    // focusing phase (mod 2pi) AND the radius-dependent group delay (dphi/domega).
    // A single geometric DOF traces only a 1-D curve in the (phase, GD) plane, so
    // the library spans 2-D either by fill x height (multi-etch / grayscale) or by
    // SHAPE variety at one height (single-etch, fabricable). See achromatic.hpp.
    py::class_<DispersiveAtom>(m, "DispersiveAtom",
        "One meta-atom characterized across the band: its center phase, group "
        "delay (dphi/domega), and full per-wavelength phase/|t| response.")
        .def_readonly("fill", &DispersiveAtom::fill, "representative fill (==fill_x for a square)")
        .def_readonly("thickness_um", &DispersiveAtom::thickness_um, "Pillar height (microns).")
        .def_readonly("shape", &DispersiveAtom::shape, "Cross-section shape (MetaShape).")
        .def_readonly("fill_x", &DispersiveAtom::fill_x, "Width in x (fraction of the period).")
        .def_readonly("fill_y", &DispersiveAtom::fill_y, "Width in y (fraction of the period).")
        .def_readonly("shape_param", &DispersiveAtom::shape_param, "Shape parameter: Cross = arm width / fill; Ring = inner / outer radius.")
        .def_readonly("phase0_rad", &DispersiveAtom::phase0_rad,
                      "transmission phase at the center wavelength (wrapped)")
        .def_readonly("group_delay_fs", &DispersiveAtom::group_delay_fs,
                      "dphi/domega at center, least-squares over the band [fs]")
        .def_readonly("mean_amplitude", &DispersiveAtom::mean_amplitude, "mean |t| over the band")
        .def_readonly("min_band_amplitude", &DispersiveAtom::min_band_amplitude,
                      "smallest |t| over the band samples (a near-zero means a band zero)")
        .def_readonly("phase_fit_rms_rad", &DispersiveAtom::phase_fit_rms_rad,
                      "RMS of the unwrapped phase about its linear fit vs omega [rad]")
        .def_readonly("n_refined_samples", &DispersiveAtom::n_refined_samples,
                      "extra wavelengths solved to unwrap the phase across coarse band steps")
        .def_readonly("phase_rad", &DispersiveAtom::phase_rad, "phi(lambda) at each band sample")
        .def_readonly("amplitude", &DispersiveAtom::amplitude, "|t|(lambda) at each band sample");

    py::class_<MetaAtomSpec>(m, "MetaAtomSpec",
        "One meta-atom geometry to characterize across the band (the unit the "
        "general dispersive-library builder consumes).")
        .def(py::init([](MetaShape shape, double fill_x, double fill_y,
                         double thickness_um, double shape_param) {
                 return MetaAtomSpec{shape, fill_x, fill_y, thickness_um, shape_param};
             }),
             py::arg("shape") = MetaShape::Rectangle, py::arg("fill_x") = 0.5,
             py::arg("fill_y") = 0.5, py::arg("thickness_um") = 0.6,
             py::arg("shape_param") = 0.5,
             "Shape, widths in x and y (fractions of the period), height "
             "(microns) and shape parameter.")
        .def_readwrite("shape", &MetaAtomSpec::shape, "Cross-section shape (MetaShape).")
        .def_readwrite("fill_x", &MetaAtomSpec::fill_x, "Width in x (fraction of the period).")
        .def_readwrite("fill_y", &MetaAtomSpec::fill_y, "Width in y (fraction of the period).")
        .def_readwrite("thickness_um", &MetaAtomSpec::thickness_um, "Pillar height (microns).")
        .def_readwrite("shape_param", &MetaAtomSpec::shape_param, "Shape parameter: Cross = arm width / fill; Ring = inner / outer radius.");

    py::class_<DispersiveLibrary>(m, "DispersiveLibrary",
        "A meta-atom library characterized over a wavelength band, ready for the "
        "achromatic two-objective selection. Atoms span the (phase, group-delay) "
        "plane (via fill x height, or shapes at one height).")
        .def_readonly("wavelengths_um", &DispersiveLibrary::wavelengths_um, "band samples (ascending)")
        .def_readonly("center_wavelength_um", &DispersiveLibrary::center_wavelength_um, "Base-phase reference wavelength (microns).")
        .def_readonly("center_index", &DispersiveLibrary::center_index, "Index of the center wavelength in wavelengths_um.")
        .def_readonly("period_um", &DispersiveLibrary::period_um, "Lattice period (microns).")
        .def_readonly("n_fill", &DispersiveLibrary::n_fill, "Fill samples in the grid.")
        .def_readonly("n_height", &DispersiveLibrary::n_height, "Height samples in the grid (up to n_fill * n_height atoms before filtering).")
        .def_readonly("atoms", &DispersiveLibrary::atoms, "the characterized meta-atoms")
        .def_readonly("gd_min_fs", &DispersiveLibrary::gd_min_fs, "min group delay the library supplies [fs]")
        .def_readonly("gd_max_fs", &DispersiveLibrary::gd_max_fs, "max group delay the library supplies [fs]");

    m.def("build_dispersive_library", &build_dispersive_library, py::arg("pillar"),
          py::arg("background"), py::arg("incident"), py::arg("substrate"),
          py::arg("period_um"), py::arg("band_wavelengths_um"),
          py::arg("center_wavelength_um"), py::arg("fill_min"), py::arg("fill_max"),
          py::arg("n_fills"), py::arg("thick_lo"), py::arg("thick_hi"),
          py::arg("n_heights"), py::arg("M"),
          py::arg("min_band_amplitude") = 0.05, py::arg("max_phase_fit_rms_rad") = 0.8,
          "Build a dispersive library over a fill x height grid (so the (phase, "
          "group-delay) plane is covered): each atom is solved at EVERY band "
          "wavelength; group delay = least-squares slope of unwrapped phase vs "
          "angular frequency. n_heights==1 gives a single-DOF (1-etch) library. "
          "Atoms whose phase is far from linear in omega (an unwrap slip makes the group "
          "delay wrong by several fs) are dropped: min_band_amplitude is the smallest "
          "allowed |t| at any band sample and max_phase_fit_rms_rad the largest allowed "
          "RMS residual of the linear phase fit; the library is never emptied. "
          "band_wavelengths_um must be ascending.");

    m.def("build_dispersive_library_from_specs", &build_dispersive_library_from_specs,
          py::arg("pillar"), py::arg("background"), py::arg("incident"),
          py::arg("substrate"), py::arg("period_um"), py::arg("band_wavelengths_um"),
          py::arg("center_wavelength_um"), py::arg("specs"), py::arg("M"),
          py::arg("min_band_amplitude") = 0.05, py::arg("max_phase_fit_rms_rad") = 0.8,
          "Characterize an ARBITRARY list of meta-atom geometries (MetaAtomSpec) "
          "across the band -- the general builder both grid wrappers sit on. "
          "Applies the same group-delay hygiene filters as build_dispersive_library.");

    m.def("build_single_etch_library", &build_single_etch_library, py::arg("pillar"),
          py::arg("background"), py::arg("incident"), py::arg("substrate"),
          py::arg("period_um"), py::arg("band_wavelengths_um"),
          py::arg("center_wavelength_um"), py::arg("fill_min"), py::arg("fill_max"),
          py::arg("n_fills"), py::arg("thickness_um"), py::arg("M"),
          py::arg("min_band_amplitude") = 0.05, py::arg("max_phase_fit_rms_rad") = 0.8,
          "Build a SINGLE-ETCH dispersive library: every atom shares one height; "
          "the (phase, group-delay) plane is spanned by varying SHAPE (square + "
          "circle fill sweep, cross x arm-width, ring x inner-radius) instead of "
          "depth. Fabricable in one lithography step; smaller GD span than fill x "
          "height (taller pillars accumulate more delay -> use ~AR-4 thickness). "
          "Applies the same group-delay hygiene filters as build_dispersive_library.");

    py::class_<AchromaticDesign>(m, "AchromaticDesign",
        "A broadband focusing metalens: per site, the atom matching both the base "
        "phase and the radius-dependent group delay.")
        .def_readonly("n_cells", &AchromaticDesign::n_cells, "Cells across the square aperture.")
        .def_readonly("period_um", &AchromaticDesign::period_um, "Lattice period (microns).")
        .def_readonly("atom_index", &AchromaticDesign::atom_index,
                      "per site -> index into DispersiveLibrary.atoms")
        .def_readonly("center_wavelength_um", &AchromaticDesign::center_wavelength_um, "Base-phase reference wavelength (microns).")
        .def_readonly("focal_length_um", &AchromaticDesign::focal_length_um, "Target focal length (microns).")
        .def_readonly("diameter_um", &AchromaticDesign::diameter_um, "Aperture width (microns).")
        .def_readonly("rms_phase_error_deg", &AchromaticDesign::rms_phase_error_deg,
                      "base-phase residual at the center wavelength")
        .def_readonly("rms_group_delay_error_fs", &AchromaticDesign::rms_group_delay_error_fs,
                      "group-delay residual (the achromatic lever)")
        .def_readonly("mean_amplitude", &AchromaticDesign::mean_amplitude, "Mean |t| over the aperture.")
        .def_readonly("required_gd_span_fs", &AchromaticDesign::required_gd_span_fs,
                      "group-delay span the design demanded")
        .def_readonly("available_gd_span_fs", &AchromaticDesign::available_gd_span_fs,
                      "span the library could supply")
        .def_readonly("gd_coverage", &AchromaticDesign::gd_coverage,
                      "available/required (>=1 => library is sufficient)")
        .def_readonly("single_height", &AchromaticDesign::single_height,
                      "did every chosen atom share one height? (fabricable in one etch)")
        .def_readonly("min_height_um", &AchromaticDesign::min_height_um, "Lowest chosen pillar height (microns).")
        .def_readonly("max_height_um", &AchromaticDesign::max_height_um, "Tallest chosen pillar height (microns).")
        .def_property_readonly("fill_map",
            [](const AchromaticDesign& d) {
                return to_2d_array(d.fill_map, d.n_cells, d.n_cells);
            },
            "n_cells x n_cells numpy array of chosen pillar fills (row-major).")
        .def_property_readonly("thickness_map",
            [](const AchromaticDesign& d) {
                return to_2d_array(d.thickness_map, d.n_cells, d.n_cells);
            },
            "n_cells x n_cells numpy array of chosen pillar heights (row-major).");

    m.def("design_achromatic_metalens", &design_achromatic_metalens, py::arg("lib"),
          py::arg("focal_length_um"), py::arg("diameter_um"),
          py::arg("gd_weight") = 1.0, py::arg("amplitude_weight") = 0.25,
          "Two-objective atom selection: at each site match BOTH the base focusing "
          "phase (mod 2pi) and the radius-dependent group delay. gd_weight scales "
          "the group-delay objective (~1 balances center vs band-edge focus); "
          "gd_weight=0 reproduces a standard dispersion-blind design from the same "
          "library (the achromatic baseline).");

    py::class_<AchromaticFocalPoint>(m, "AchromaticFocalPoint",
        "Focal length at one band wavelength (rigorous, from the library's stored "
        "per-atom band response).")
        .def_readonly("wavelength_um", &AchromaticFocalPoint::wavelength_um, "Band wavelength (microns).")
        .def_readonly("focal_length_um", &AchromaticFocalPoint::focal_length_um, "Position of the on-axis intensity peak (microns).")
        .def_readonly("rel_peak", &AchromaticFocalPoint::rel_peak,
                      "on-axis peak relative to the center-wavelength design point");

    m.def("verify_achromatic_focus", &verify_achromatic_focus, py::arg("lib"),
          py::arg("design"),
          "Focal length vs wavelength for a design, using the library's STORED "
          "per-atom band response (no new RCWA solves). Flat f(lambda) = achromatic.");

    m.def("to_metalens_design", &to_metalens_design, py::arg("design"),
          "Adapt an AchromaticDesign to the plain MetalensDesign the GDS writer / "
          "analysis battery consume (in-plane footprints only; multi-height etch "
          "depths are not encoded in a single GDS layer -- see single_height).");

    // ---- achromatic Pancharatnam-Berry (geometric phase + dispersion) -------
    // The MODERN single-etch achromat. The geometric (PB) phase sets the base
    // profile EXACTLY by rotating a birefringent atom (wavelength-independent), so
    // the atom is chosen PURELY for its group delay -- ONE objective, base-phase RMS
    // ~0 by construction (unlike the propagation-phase achromat, which must hit both
    // phase and group delay and leaves a residual). Every site shares one etch depth
    // (rotated rectangles of varying footprint) -> a single fabrication step. See
    // pb_achromatic.hpp.
    py::class_<DispersivePbAtom>(m, "DispersivePbAtom",
        "One BIREFRINGENT meta-atom characterized across the band by its spin-flip "
        "(cross-circular) transmission a_cross(omega) = (t_x - t_y)/2 -- the "
        "amplitude a PB site contributes once rotated.")
        .def_readonly("fill_x", &DispersivePbAtom::fill_x, "Pillar width in x (fraction of the period).")
        .def_readonly("fill_y", &DispersivePbAtom::fill_y, "Pillar width in y (fraction of the period).")
        .def_readonly("thickness_um", &DispersivePbAtom::thickness_um, "Pillar height (microns).")
        .def_readonly("phase0_rad", &DispersivePbAtom::phase0_rad,
                      "arg(a_cross) at the center wavelength (wrapped)")
        .def_readonly("group_delay_fs", &DispersivePbAtom::group_delay_fs,
                      "d(arg a_cross)/d(omega), least-squares over the band [fs]")
        .def_readonly("mean_amplitude", &DispersivePbAtom::mean_amplitude,
                      "mean |a_cross| over the band (apodization proxy)")
        .def_readonly("mean_conversion", &DispersivePbAtom::mean_conversion,
                      "mean |a_cross|^2 (spin-flip efficiency)")
        .def_readonly("min_band_amplitude", &DispersivePbAtom::min_band_amplitude,
                      "smallest |a_cross| over the band samples (a near-zero means a band zero)")
        .def_readonly("phase_fit_rms_rad", &DispersivePbAtom::phase_fit_rms_rad,
                      "RMS of the unwrapped phase about its linear fit vs omega [rad]")
        .def_readonly("n_refined_samples", &DispersivePbAtom::n_refined_samples,
                      "extra wavelengths solved to unwrap the phase across coarse band steps")
        .def_readonly("retardance_center_deg", &DispersivePbAtom::retardance_center_deg,
                      "wrap(arg t_x - arg t_y) at center (ideal 180 = half-wave plate)")
        .def_readonly("cross", &DispersivePbAtom::cross,
                      "a_cross(lambda) at each band sample (complex: amplitude and phase), "
                      "aligned with DispersivePbLibrary.wavelengths_um");

    py::class_<DispersivePbLibrary>(m, "DispersivePbLibrary",
        "A dispersive BIREFRINGENT library at ONE etch depth (atoms span a "
        "(fill_x, fill_y) grid so the group delay varies while the height is fixed) "
        "-- a fabricable single-etch achromat, ready for the PB selection.")
        .def_readonly("wavelengths_um", &DispersivePbLibrary::wavelengths_um, "band samples (ascending)")
        .def_readonly("center_wavelength_um", &DispersivePbLibrary::center_wavelength_um, "Base-phase reference wavelength (microns).")
        .def_readonly("center_index", &DispersivePbLibrary::center_index, "Index of the center wavelength in wavelengths_um.")
        .def_readonly("period_um", &DispersivePbLibrary::period_um, "Lattice period (microns).")
        .def_readonly("thickness_um", &DispersivePbLibrary::thickness_um, "the single shared etch depth")
        .def_readonly("n_fill", &DispersivePbLibrary::n_fill, "grid side (atoms = n_fill*n_fill before filtering)")
        .def_readonly("atoms", &DispersivePbLibrary::atoms, "the birefringent atoms kept after the amplitude filter")
        .def_readonly("gd_min_fs", &DispersivePbLibrary::gd_min_fs, "min group delay supplied [fs]")
        .def_readonly("gd_max_fs", &DispersivePbLibrary::gd_max_fs, "max group delay supplied [fs]");

    m.def("build_dispersive_pb_library", &build_dispersive_pb_library,
          py::arg("pillar"), py::arg("background"), py::arg("incident"),
          py::arg("substrate"), py::arg("period_um"), py::arg("band_wavelengths_um"),
          py::arg("center_wavelength_um"), py::arg("fill_min"), py::arg("fill_max"),
          py::arg("n_fills"), py::arg("thickness_um"), py::arg("M"),
          py::arg("min_amplitude") = 0.30, py::arg("min_band_amplitude") = 0.05,
          py::arg("max_phase_fit_rms_rad") = 1.0,
          "Build a dispersive birefringent library over a (fill_x, fill_y) grid at a "
          "SINGLE height: two RCWA solves/atom/wavelength give t_x, t_y -> the "
          "spin-flip amplitude a_cross and its group delay (least-squares slope of "
          "the unwrapped phase vs angular frequency). A non-birefringent atom "
          "(fill_x == fill_y) has a_cross ~ 0 and a garbage group delay; min_amplitude "
          "drops atoms whose mean |a_cross| is below it so only usable PB atoms remain. "
          "An atom can pass that mean floor yet have a_cross ~ 0 at one band sample, "
          "where the unwrap can slip by 2*pi and the group delay is wrong: "
          "min_band_amplitude drops atoms whose smallest |a_cross| is below it, and "
          "max_phase_fit_rms_rad drops atoms whose unwrapped phase is far from linear "
          "in omega. band_wavelengths_um must be ascending.");

    py::class_<PbAchromaticDesign>(m, "PbAchromaticDesign",
        "An achromatic PB focusing metalens: per site, the atom whose GROUP DELAY "
        "best matches the radius-dependent target, rotated so the base phase is hit "
        "EXACTLY. Single etch depth (rotated rectangles of varying footprint).")
        .def_readonly("n_cells", &PbAchromaticDesign::n_cells, "Cells across the square aperture.")
        .def_readonly("period_um", &PbAchromaticDesign::period_um, "Lattice period (microns).")
        .def_readonly("thickness_um", &PbAchromaticDesign::thickness_um, "single etch depth")
        .def_readonly("handedness", &PbAchromaticDesign::handedness, "+1 RCP illumination, -1 LCP")
        .def_readonly("atom_index", &PbAchromaticDesign::atom_index,
                      "per site -> index into DispersivePbLibrary.atoms")
        .def_readonly("center_wavelength_um", &PbAchromaticDesign::center_wavelength_um, "Base-phase reference wavelength (microns).")
        .def_readonly("focal_length_um", &PbAchromaticDesign::focal_length_um, "Target focal length (microns).")
        .def_readonly("diameter_um", &PbAchromaticDesign::diameter_um, "Aperture width (microns).")
        .def_readonly("rms_phase_error_deg", &PbAchromaticDesign::rms_phase_error_deg,
                      "base-phase residual at center (~0: geometric phase is exact)")
        .def_readonly("rms_group_delay_error_fs", &PbAchromaticDesign::rms_group_delay_error_fs,
                      "group-delay residual (the achromatic lever)")
        .def_readonly("mean_amplitude", &PbAchromaticDesign::mean_amplitude,
                      "mean |a_cross| over the aperture")
        .def_readonly("mean_conversion", &PbAchromaticDesign::mean_conversion,
                      "mean |a_cross|^2 (the spin-flip efficiency cap)")
        .def_readonly("required_gd_span_fs", &PbAchromaticDesign::required_gd_span_fs,
                      "group-delay span the design demanded")
        .def_readonly("available_gd_span_fs", &PbAchromaticDesign::available_gd_span_fs,
                      "span the library could supply")
        .def_readonly("gd_coverage", &PbAchromaticDesign::gd_coverage,
                      "available/required (>=1 => library is sufficient)")
        .def_property_readonly("rotation_deg",
            [](const PbAchromaticDesign& d) {
                std::vector<double> deg(d.rotation_rad.size());
                for (size_t i = 0; i < d.rotation_rad.size(); ++i)
                    deg[i] = d.rotation_rad[i] * 180.0 / 3.14159265358979323846;
                return to_2d_array(deg, d.n_cells, d.n_cells);
            },
            "n_cells x n_cells numpy array of per-site geometric-phase rotation (degrees).")
        .def_property_readonly("fill_x_map",
            [](const PbAchromaticDesign& d) {
                return to_2d_array(d.fill_x_map, d.n_cells, d.n_cells);
            },
            "n_cells x n_cells numpy array of chosen rectangle x-footprints (row-major).")
        .def_property_readonly("fill_y_map",
            [](const PbAchromaticDesign& d) {
                return to_2d_array(d.fill_y_map, d.n_cells, d.n_cells);
            },
            "n_cells x n_cells numpy array of chosen rectangle y-footprints (row-major).");

    m.def("design_pb_achromatic_metalens", &design_pb_achromatic_metalens,
          py::arg("lib"), py::arg("focal_length_um"), py::arg("diameter_um"),
          py::arg("handedness") = 1, py::arg("gd_weight") = 1.0,
          py::arg("amplitude_weight") = 0.25,
          "Design an achromatic PB focusing metalens. Per site: (1) pick the atom "
          "whose GROUP DELAY best matches the radius-dependent target (the ONLY "
          "library constraint -- geometric phase handles the base phase); (2) set "
          "the rotation so the base phase is hit EXACTLY. gd_weight=0 ignores group "
          "delay -> a STANDARD (chromatic) PB lens from the same library (the "
          "baseline); gd_weight>0 engages dispersion engineering. amplitude_weight "
          "biases toward higher spin-flip conversion.");

    m.def("verify_pb_achromatic_focus", &verify_pb_achromatic_focus, py::arg("lib"),
          py::arg("design"),
          "Focal length vs wavelength using the library's STORED per-atom band "
          "response (no new RCWA): propagate the aperture with each site's realized "
          "cross transmission a_cross(omega)*exp(i*phi_geo). Flat f(lambda) = "
          "achromatic. Returns a list of AchromaticFocalPoint.");
}
