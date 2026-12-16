#include "WireCellGen/SignalVeto.h"

#include "WireCellAux/FrameTools.h"
#include "WireCellAux/SimpleFrame.h"
#include "WireCellUtil/NamedFactory.h"

#include <algorithm>
#include <cmath>

WIRECELL_FACTORY(SignalVeto, WireCell::Gen::SignalVeto,
                 WireCell::INamed,
                 WireCell::IFrameFilter, WireCell::IConfigurable)

using namespace WireCell;
using namespace WireCell::Gen;

static double median_of(std::vector<float>& v)
{
    auto mid = v.begin() + v.size() / 2;
    std::nth_element(v.begin(), mid, v.end());
    return *mid;
}

std::pair<double, double> Veto::median_spread(const std::vector<float>& wave)
{
    if (wave.empty()) return {0.0, 0.0};
    std::vector<float> tmp(wave);
    const double med = median_of(tmp);
    for (auto& x : tmp) x = std::abs(x - med);
    return {med, 1.4826 * median_of(tmp)};
}

Veto::Ranges Veto::find(const std::vector<float>& wave, double nsigma, int pad, int min_ticks)
{
    Ranges out;
    const int n = static_cast<int>(wave.size());
    if (n == 0) return out;
    const auto [med, spread] = median_spread(wave);
    const double thresh = nsigma * spread;
    if (min_ticks < 1) min_ticks = 1;

    int i = 0;
    while (i < n) {
        if (std::abs(wave[i] - med) <= thresh) {
            ++i;
            continue;
        }
        int j = i;
        while (j < n && std::abs(wave[j] - med) > thresh) ++j;
        if (j - i >= min_ticks) {
            const int beg = std::max(0, i - pad);
            const int end = std::min(n, j + pad);
            if (!out.empty() && beg <= out.back().second) {
                out.back().second = std::max(out.back().second, end);
            }
            else {
                out.emplace_back(beg, end);
            }
        }
        i = j;
    }
    return out;
}

Veto::Ranges Veto::clean(const Ranges& vetoed, int size)
{
    Ranges out;
    int at = 0;
    for (const auto& [beg, end] : vetoed) {
        if (beg > at) out.emplace_back(at, std::min(beg, size));
        at = std::max(at, end);
    }
    if (at < size) out.emplace_back(at, size);
    return out;
}

SignalVeto::SignalVeto()
  : Aux::Logger("SignalVeto", "gen")
{
}
SignalVeto::~SignalVeto() {}

WireCell::Configuration SignalVeto::default_configuration() const
{
    Configuration cfg;
    cfg["tag"] = m_tag;
    cfg["label"] = m_label;
    cfg["nsigma"] = m_nsigma;
    cfg["pad"] = m_pad;
    cfg["min_ticks"] = m_min_ticks;
    return cfg;
}

void SignalVeto::configure(const WireCell::Configuration& cfg)
{
    m_tag = get(cfg, "tag", m_tag);
    m_label = get(cfg, "label", m_label);
    m_nsigma = get(cfg, "nsigma", m_nsigma);
    m_pad = get(cfg, "pad", m_pad);
    m_min_ticks = get(cfg, "min_ticks", m_min_ticks);
}

bool SignalVeto::operator()(const input_pointer& in, output_pointer& out)
{
    out = nullptr;
    if (!in) {  // EOS
        log->debug("EOS at call={}", m_count);
        return true;
    }

    auto traces = m_tag.empty() ? Aux::untagged_traces(in) : Aux::tagged_traces(in, m_tag);

    auto cmm = in->masks();
    auto& masks = cmm[m_label];
    std::size_t nranges = 0, nticks = 0, ntotal = 0;
    for (const auto& trace : traces) {
        const auto& wave = trace->charge();
        ntotal += wave.size();
        const int tbin = trace->tbin();
        for (const auto& [beg, end] : Veto::find(wave, m_nsigma, m_pad, m_min_ticks)) {
            masks[trace->channel()].emplace_back(tbin + beg, tbin + end);
            ++nranges;
            nticks += end - beg;
        }
    }

    auto sf = std::make_shared<Aux::SimpleFrame>(in->ident(), in->time(), in->traces(), in->tick(), cmm);
    for (const auto& ftag : in->frame_tags()) sf->tag_frame(ftag);
    for (const auto& ttag : in->trace_tags()) {
        sf->tag_traces(ttag, in->tagged_traces(ttag), in->trace_summary(ttag));
    }
    out = sf;

    log->debug("call={} traces={} vetoed {} ranges, {} of {} ticks",
               m_count, traces.size(), nranges, nticks, ntotal);
    ++m_count;
    return true;
}
