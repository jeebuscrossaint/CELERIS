#include "celeris/rcwa/grating1d.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace celeris {

namespace {
// Fourier coefficient of a binary function that takes value `a` over the ridge
// (fraction `fill`, centered at x=0) and `b` over the groove.
cdouble binary_fourier(cdouble a, cdouble b, double fill, int h) {
    if (h == 0) return fill * a + (1.0 - fill) * b;
    const double x = pi * h * fill;
    return (a - b) * (std::sin(x) / (pi * h));
}

// Fourier coefficient of a function equal to `a` on every segment and `b`
// elsewhere: b·δ_h0 + (a − b)·Σ_s w_s·sinc(h w_s)·exp(−i2π h c_s).
cdouble segments_fourier(cdouble a, cdouble b, const std::vector<Segment1D>& segs,
                         int h) {
    cdouble sum{0.0, 0.0};
    for (const Segment1D& s : segs) {
        const double env = (h == 0) ? s.width : std::sin(pi * h * s.width) / (pi * h);
        sum += env * std::exp(cdouble{0.0, -2.0 * pi * h * s.center});
    }
    return (h == 0 ? b : cdouble{0.0, 0.0}) + (a - b) * sum;
}
} // namespace

void GratingLayer1D::validate_segments() const {
    std::vector<Segment1D> s = segments;
    std::sort(s.begin(), s.end(),
              [](const Segment1D& x, const Segment1D& y) { return x.center < y.center; });
    const double tol = 1e-12;
    for (std::size_t i = 0; i < s.size(); ++i) {
        if (!(s[i].width > 0.0))
            throw std::invalid_argument("GratingLayer1D: segment width must be > 0");
        if (s[i].center - s[i].width / 2 < -0.5 - tol ||
            s[i].center + s[i].width / 2 > 0.5 + tol)
            throw std::invalid_argument("GratingLayer1D: segment outside [-0.5, 0.5]");
        if (i > 0 && s[i - 1].center + s[i - 1].width / 2 > s[i].center - s[i].width / 2 + tol)
            throw std::invalid_argument("GratingLayer1D: segments overlap");
    }
}

cdouble BinaryGrating1D::eps_fourier(int h, double wavelength_um) const {
    return binary_fourier(ridge.permittivity(wavelength_um),
                          groove.permittivity(wavelength_um), fill, h);
}

cdouble BinaryGrating1D::eps_inv_fourier(int h, double wavelength_um) const {
    return binary_fourier(1.0 / ridge.permittivity(wavelength_um),
                          1.0 / groove.permittivity(wavelength_um), fill, h);
}

cdouble GratingLayer1D::eps_fourier(int h, double wavelength_um) const {
    if (!segments.empty())
        return segments_fourier(ridge.permittivity(wavelength_um),
                                groove.permittivity(wavelength_um), segments, h);
    return binary_fourier(ridge.permittivity(wavelength_um),
                          groove.permittivity(wavelength_um), fill, h);
}

cdouble GratingLayer1D::eps_inv_fourier(int h, double wavelength_um) const {
    if (!segments.empty())
        return segments_fourier(1.0 / ridge.permittivity(wavelength_um),
                                1.0 / groove.permittivity(wavelength_um), segments, h);
    return binary_fourier(1.0 / ridge.permittivity(wavelength_um),
                          1.0 / groove.permittivity(wavelength_um), fill, h);
}

} // namespace celeris
