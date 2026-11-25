#include "WireCellGen/MorseDepos.h"

#include "WireCellIface/IAnodePlane.h"
#include "WireCellAux/SimpleDepo.h"
#include "WireCellAux/SimpleDepoSet.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/NamedFactory.h"

#include <cmath>

WIRECELL_FACTORY(MorseDepos, WireCell::Gen::MorseDepos,
                 WireCell::INamed,
                 WireCell::IDepoSetFilter, WireCell::IConfigurable)

using namespace WireCell;
using namespace WireCell::Gen;

int Morse::ntracks(const Params& par)
{
    // One track at each impact position from zero to half a pitch.
    return 1 + static_cast<int>(std::lround(0.5 / par.impact_jump));
}

int Morse::nsteps(const Params& par)
{
    return 1 + static_cast<int>(std::lround(par.length / par.step_size));
}

IDepo::vector Morse::generate(const std::vector<Plane>& planes, const Params& par)
{
    const int ntrk = ntracks(par);
    const int npts = nsteps(par);
    // Electrons carry negative charge.
    const double charge = -std::abs(par.electron_density * par.length / npts);

    IDepo::vector depos;
    depos.reserve(planes.size() * ntrk * npts);
    int id = 0;
    for (const auto& plane : planes) {
        const double time = par.time_jump * (0.5 + plane.index);
        for (int itrk = 0; itrk < ntrk; ++itrk) {
            const double pdist = itrk * plane.pitch_mag * (par.pitch_jump + par.impact_jump);
            const Point cen = plane.center + pdist * plane.pitch;
            for (int ipt = 0; ipt < npts; ++ipt) {
                const double frac = npts == 1 ? 0.0 : static_cast<double>(ipt) / (npts - 1) - 0.5;
                const Point pos = cen + (frac * par.length) * plane.wire;
                depos.push_back(std::make_shared<Aux::SimpleDepo>(time, pos, charge, nullptr, 0.0, 0.0, id));
                ++id;
            }
        }
    }
    return depos;
}

MorseDepos::MorseDepos()
  : Aux::Logger("MorseDepos", "gen")
{
}
MorseDepos::~MorseDepos() {}

WireCell::Configuration MorseDepos::default_configuration() const
{
    Configuration cfg;
    cfg["anode"] = "AnodePlane";
    cfg["face"] = 0;
    cfg["planes"][0] = 0;
    cfg["planes"][1] = 1;
    cfg["planes"][2] = 2;
    cfg["response"] = 10 * units::cm;
    // response_x has no default: see header.
    cfg["length"] = m_params.length;
    cfg["step_size"] = m_params.step_size;
    cfg["time_jump"] = m_params.time_jump;
    cfg["pitch_jump"] = m_params.pitch_jump;
    cfg["impact_jump"] = m_params.impact_jump;
    cfg["electron_density"] = m_params.electron_density;
    return cfg;
}

void MorseDepos::configure(const WireCell::Configuration& cfg)
{
    m_params.length = get(cfg, "length", m_params.length);
    m_params.step_size = get(cfg, "step_size", m_params.step_size);
    m_params.time_jump = get(cfg, "time_jump", m_params.time_jump);
    m_params.pitch_jump = get(cfg, "pitch_jump", m_params.pitch_jump);
    m_params.impact_jump = get(cfg, "impact_jump", m_params.impact_jump);
    m_params.electron_density = get(cfg, "electron_density", m_params.electron_density);
    if (m_params.step_size <= 0 || m_params.impact_jump <= 0 || m_params.length < 0) {
        raise<ValueError>("MorseDepos: step_size and impact_jump must be positive, length not negative");
    }

    auto anode = Factory::find_tn<IAnodePlane>(get<std::string>(cfg, "anode", "AnodePlane"));
    const int face_ident = get(cfg, "face", 0);
    auto face = anode->face(face_ident);
    if (!face) {
        raise<ValueError>("MorseDepos: anode %d has no face %d", anode->ident(), face_ident);
    }
    auto wplanes = face->planes();
    if (wplanes.empty()) {
        raise<ValueError>("MorseDepos: face %d has no planes", face_ident);
    }

    // The X of the response plane.
    double refx = 0;
    if (cfg.isMember("response_x") && !cfg["response_x"].isNull()) {
        refx = cfg["response_x"].asDouble();
    }
    else {
        double sumx = 0;
        std::size_t n = 0;
        for (const auto& wire : wplanes.back()->wires()) {
            const auto ray = wire->ray();
            sumx += ray.first.x() + ray.second.x();
            n += 2;
        }
        // dirx is the direction of the drift, pointing to the wires.
        refx = sumx / n - face->dirx() * get(cfg, "response", 10 * units::cm);
    }

    std::vector<int> want;
    if (cfg.isMember("planes")) {
        for (const auto& jp : cfg["planes"]) want.push_back(jp.asInt());
    }
    else {
        want = {0, 1, 2};
    }

    m_planes.clear();
    for (int index : want) {
        if (index < 0 || index >= static_cast<int>(wplanes.size())) {
            raise<ValueError>("MorseDepos: no plane %d in face %d", index, face_ident);
        }
        const auto& wplane = wplanes[index];
        const auto* pimpos = wplane->pimpos();
        const auto& wires = wplane->wires();
        if (wires.empty()) {
            raise<ValueError>("MorseDepos: plane %d has no wires", index);
        }
        Morse::Plane mp;
        mp.index = index;
        mp.center = wires[wires.size() / 2]->center();
        mp.center.x(refx);
        mp.wire = pimpos->axis(1);
        mp.pitch = pimpos->axis(2);
        mp.pitch_mag = pimpos->region_binning().binsize();
        m_planes.push_back(mp);
        log->debug("plane {}: center {} wire {} pitch {} mag {}",
                   index, mp.center, mp.wire, mp.pitch, mp.pitch_mag);
    }
    m_depos = Morse::generate(m_planes, m_params);
    log->debug("anode {} face {}: {} depos at x={} in {} planes, {} tracks of {} depos each",
               anode->ident(), face_ident, m_depos.size(), refx, m_planes.size(),
               Morse::ntracks(m_params), Morse::nsteps(m_params));
}

bool MorseDepos::operator()(const input_pointer& in, output_pointer& out)
{
    out = nullptr;
    if (!in) {  // EOS
        log->debug("EOS at call={}", m_count);
        return true;
    }
    out = std::make_shared<Aux::SimpleDepoSet>(in->ident(), m_depos);
    ++m_count;
    return true;
}
