// Structural EOS evaluation, included once by scf.cpp for the SCF solver.
namespace scf {
namespace {
    template <class T>
    T power(T x, double n) {
        if (n == 1.5)
            return x * std::sqrt(x);
        if (n == 1)
            return x;
        if (n == 3)
            return x * x * x;
        return std::pow(x, n);
    }

    // The amplitude can bring an out-of-range power back into range.
    // Keep the ordinary n <= 3 density loop in double precision.
    double scaledPower(double scale, double x, double n) {
        if (n <= 3 && x >= 0x1p-340 && x <= 0x1p340)
            return scale * power(x, n);
        return scale * power(static_cast<long double>(x), n);
    }

    double inversePower(double rho, double scale, double n) {
        if (rho >= 0x1p-500 && rho <= 0x1p500 && scale >= 0x1p-500 && scale <= 0x1p500)
            return power(rho / scale, 1 / n);
        return std::pow(static_cast<long double>(rho) / scale, 1.L / n);
    }

    bool positive(double x) {
        return x > 0 && std::isfinite(x);
    }

    void check(Star const& s) {
        if (!(s.mesaCoreRadius >= 0 && s.mesaCoreRadius < 1) ||
            (s.mesaProfile.empty() && s.mesaCoreRadius != 0))
            throw std::invalid_argument(
                "SCF mesaCoreRadius requires a profile and a radius fraction in [0,1)");
        if ((s.mesaParticle && s.mesaCoreRadius == 0) ||
            (s.mesaRotation && s.mesaProfile.empty()) ||
            (s.mesaMass != 0 && ((!s.mesaParticle && !s.mesaRotation) || !positive(s.mesaMass))))
            throw std::invalid_argument(
                "SCF mesaRotation needs a profile, mesaParticle needs a core cut, and a positive "
                "mesaMass override requires one of these modes");
        if (!s.mesaProfile.empty() &&
            (s.coreIndex || s.densityJump != 1 || s.interface != .5 || s.index != 1.5))
            throw std::invalid_argument("SCF MESA replaces the polytropic structure parameters");
        if (!positive(s.index) || !(s.coreIndex >= 0 && std::isfinite(s.coreIndex)) ||
            !(s.densityJump >= 1 && std::isfinite(s.densityJump)) ||
            !(s.interface > 0 && s.interface < 1) || (!s.coreIndex && s.densityJump != 1))
            throw std::invalid_argument("SCF requires positive indices, 0 < interface < 1 and "
                                        "a density jump >= 1 only for bipolytropes");
    }
}    // namespace

double Particle::enclosedMass(double r) const {
    return mass ? mass * detail::splineMass(r / softening) : 0.;
}

double Particle::potential(double r, double G) const {
    if (!mass)
        return 0;
    if (r >= 2 * softening)
        return -G * mass / r;
    double const u = r / softening;
    // The inner polynomial includes the finite central value. Near 2h use
    // the Newtonian potential plus its compact correction.
    if (u <= 1)
        return -G * mass / softening * (1.4 + u * u * (-2. / 3 + u * u * (.3 - .1 * u)));
    double const v = 2 - u;
    return -G * mass / r * (1 - v * v * v * v * v * (.1 - v / 30));
}

Structure Structure::make(Star const& s, double centralH, double scale) {
    check(s);
    if (!positive(centralH) || !positive(scale))
        throw std::invalid_argument("SCF requires positive central enthalpy and amplitude");
    Structure e{s.index, s.coreIndex, scale};
    if (!s.mesaProfile.empty()) {
        e.mesa = std::make_shared<MesaProfile>(s);
        e.mesa->setScale(e, centralH);
    } else if (s.coreIndex) {
        e.interfaceH = s.interface * centralH;
        e.envelopeDensity = scaledPower(scale, e.interfaceH, s.index);
        e.coreDensity = s.densityJump * e.envelopeDensity;
        // P_i = rho_e H_i/(n_e+1) = rho_c h_ci/(n_c+1).
        e.coreH = (s.coreIndex + 1.L) * e.interfaceH / ((s.index + 1.L) * s.densityJump);
    }
    return e;
}

double Structure::density(double h) const {
    if (h <= 0)
        return 0;
    if (coreIndex && h > interfaceH) {
        // Form the ratio in extended range too, before the density scale
        // brings the polytropic power back into double range.
        if (coreH < 0x1p-500 || h > 0x1p500) {
            long double const delta = static_cast<long double>(h) - interfaceH;
            return coreDensity * power(1 + delta / coreH, coreIndex);
        }
        return scaledPower(coreDensity, 1 + (h - interfaceH) / coreH, coreIndex);
    }
    if (mesa)
        return amplitude * mesa->density(h / mesaH);
    return scaledPower(amplitude, h, index);
}

double Structure::enthalpy(double rho) const {
    if (rho == 0)
        return 0;
    if (core(rho)) {
        if (rho < coreDensity)
            throw std::domain_error("Density inside the SCF core discontinuity");
        // The root itself may exceed double range before multiplying by coreH.
        if (coreDensity < 0x1p-500 || rho > 0x1p500 || coreIndex < 1) {
            long double const ratio = static_cast<long double>(rho) / coreDensity;
            return interfaceH + coreH * (std::pow(ratio, 1.L / coreIndex) - 1);
        }
        return interfaceH + coreH * (power(rho / coreDensity, 1 / coreIndex) - 1);
    }
    if (!(rho > 0))
        throw std::domain_error("Invalid SCF density");
    if (mesa)
        return mesaH * mesa->enthalpy(rho / amplitude);
    return inversePower(rho, amplitude, index);
}

double Structure::mesaDensityScale() const {
    if (!mesa)
        throw std::logic_error("SCF model has no MESA profile");
    return amplitude / mesa->densityUnit();
}
double Structure::mesaEnthalpyScale() const {
    if (!mesa)
        throw std::logic_error("SCF model has no MESA profile");
    return mesaH / mesa->enthalpyUnit();
}
double Structure::pressure(double rho) const {
    if (mesa && !core(rho)) {
        if (rho == 0)
            return 0;
        if (!(rho > 0))
            throw std::domain_error("Invalid SCF density");
        return amplitude * mesaH * mesa->pressure(rho / amplitude);
    }
    double const h = enthalpy(rho);
    long double const density = rho;
    return core(rho) ? density * (coreH + (h - interfaceH)) / (coreIndex + 1) :
                       density * h / (index + 1);
}
}    // namespace scf
