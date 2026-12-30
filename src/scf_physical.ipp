// A fixed EOS sets the mass-radius relation. Vary the Bernoulli level
// instead of accepting an arbitrary density scale at a prescribed surface.
// The trial passed to mix still has exactly the requested component masses.
double adjustSurface(Pair const& scale) {
    double error = 0;
    for (int s = 0; s < count; ++s) {
        double const ratio = scale[s] * physical->densityUnit /
            model.star[s].eos.mesa->densityUnit();
        error = std::max(error, std::abs(ratio - 1));
        if (error <= p.tolerance)
            continue;
        // Damped logarithmic mass correction. Increasing the radius (fill
        // for binaries) raises C and admits more mass at fixed potential.
        double const step = p.relaxation * std::clamp(std::log(ratio), -1., 1.);
        if (p.binary)
            p.star[s].fill = std::min(.999999, p.star[s].fill * std::exp(.25 * step));
        else {
            size *= std::exp(.5 * step);
            if (!(size < .5 && size >= 4 * h))
                throw std::runtime_error("Physical MESA radius outside resolved grid");
        }
    }
    return error;
}
