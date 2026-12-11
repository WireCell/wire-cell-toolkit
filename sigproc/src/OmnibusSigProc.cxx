#include "ROI_formation.h"
#include "ROI_refinement.h"

#include "WireCellSigProc/OmnibusSigProc.h"

#include "WireCellAux/DftTools.h"

#include "WireCellAux/SimpleFrame.h"
#include "WireCellAux/SimpleTrace.h"
#include "WireCellAux/FrameTools.h"

#include "WireCellIface/IFieldResponse.h"
#include "WireCellIface/IFilterWaveform.h"
#include "WireCellIface/IChannelResponse.h"

#include "WireCellUtil/NamedFactory.h"
#include "WireCellUtil/Exceptions.h"
#include "WireCellUtil/String.h"
#include "WireCellUtil/FFTBestLength.h"
#include "WireCellUtil/Waveform.h"
#include "WireCellUtil/NumpyHelper.h"

#include <cmath>

#include "WireCellUtil/NamedFactory.h"

WIRECELL_FACTORY(OmnibusSigProc, WireCell::SigProc::OmnibusSigProc,
                 WireCell::INamed,
                 WireCell::IFrameFilter, WireCell::IConfigurable)

using namespace WireCell;

using namespace WireCell::SigProc;

using WireCell::Aux::DftTools::fwd;
using WireCell::Aux::DftTools::fwd_inplace;
using WireCell::Aux::DftTools::inv;
using WireCell::Aux::DftTools::inv_inplace;

OmnibusSigProc::OmnibusSigProc(    )
  : Aux::Logger("OmnibusSigProc", "sigproc")
{
    // get wires for each plane

    // std::cout << m_anode->channels().size() << " " << nwire_u << " " << nwire_v << " " << nwire_w << std::endl;
}

OmnibusSigProc::~OmnibusSigProc() {}

Array::array_xxc OmnibusSigProc::dft_fwd_r2c(const Array::array_xxf& arr, int axis) const
{
    return m_use_real_dft ? Aux::DftTools::fwd_r2c_real(m_dft, arr, axis)
                          : Aux::DftTools::fwd_r2c(m_dft, arr, axis);
}

Array::array_xxf OmnibusSigProc::dft_inv_c2r(const Array::array_xxc& spec, int axis) const
{
    return m_use_real_dft ? Aux::DftTools::inv_c2r_real(m_dft, spec, axis)
                          : Aux::DftTools::inv_c2r(m_dft, spec, axis);
}

Waveform::compseq_t OmnibusSigProc::dft_fwd_r2c(const Waveform::realseq_t& wave) const
{
    return m_use_real_dft ? Aux::DftTools::fwd_r2c_real(m_dft, wave)
                          : Aux::DftTools::fwd_r2c(m_dft, wave);
}

std::string WireCell::SigProc::OmnibusSigProc::OspChan::str() const
{
    std::stringstream ss;
    ss << "OspChan<c:" << channel << ",w:" << wire << ",p:" << plane << ",i:" << ident << ">";
    return ss.str();
}

void OmnibusSigProc::configure(const WireCell::Configuration& config)
{
    m_sparse = get(config, "sparse", false);

    m_fine_time_offset = get(config, "ftoffset", m_fine_time_offset);
    m_coarse_time_offset = get(config, "ctoffset", m_coarse_time_offset);
    m_anode_tn = get(config, "anode", m_anode_tn);

    std::string dft_tn = get<std::string>(config, "dft", "FftwDFT");
    m_dft = Factory::find_tn<IDFT>(dft_tn);
    m_use_real_dft = get(config, "use_real_dft", m_use_real_dft);
    m_verbose = get(config, "verbose", 0);

    // m_nticks = get(config,"nticks",m_nticks);
    if (!config["nticks"].isNull()) {
        log->warn("config: no setting \"nticks\", ignoring value {}", config["nticks"].asInt());
    }
    // m_period = get(config,"period",m_period);
    if (!config["period"].isNull()) {
        log->warn("config: no setting \"period\", ignoring value {}", config["period"].asDouble());
    }

    m_fft_flag = get(config, "fft_flag", m_fft_flag);
    if (m_fft_flag) {
      m_fft_flag = 0;
      log->warn("config: fft_flag option is broken, will use native array sizes");
    }
    m_elecresponse_tn = get(config, "elecresponse", m_elecresponse_tn);
    m_gain = get(config, "gain", m_gain);
    m_shaping_time = get(config, "shaping", m_shaping_time);
    m_inter_gain = get(config, "postgain", m_inter_gain);
    m_ADC_mV = get(config, "ADC_mV", m_ADC_mV);

    m_per_chan_resp = get(config, "per_chan_resp", m_per_chan_resp);
    m_field_response = get(config, "field_response", m_field_response);

    m_th_factor_ind = get(config, "troi_ind_th_factor", m_th_factor_ind);
    m_th_factor_col = get(config, "troi_col_th_factor", m_th_factor_col);
    m_roi_mad_rms = get(config, "roi_mad_rms", m_roi_mad_rms);
    m_pad = get(config, "troi_pad", m_pad);
    m_asy = get(config, "troi_asy", m_asy);
    m_rebin = get(config, "lroi_rebin", m_rebin);
    m_l_factor = get(config, "lroi_th_factor", m_l_factor);
    m_l_max_th = get(config, "lroi_max_th", m_l_max_th);
    m_l_factor1 = get(config, "lroi_th_factor1", m_l_factor1);
    m_l_short_length = get(config, "lroi_short_length", m_l_short_length);
    m_l_jump_one_bin = get(config, "lroi_jump_one_bin", m_l_jump_one_bin);

    m_r_th_factor = get(config, "r_th_factor", m_r_th_factor);
    m_r_fake_signal_low_th = get(config, "r_fake_signal_low_th", m_r_fake_signal_low_th);
    m_r_fake_signal_high_th = get(config, "r_fake_signal_high_th", m_r_fake_signal_high_th);
    m_r_fake_signal_low_th_ind_factor =
        get(config, "r_fake_signal_low_th_ind_factor", m_r_fake_signal_low_th_ind_factor);
    m_r_fake_signal_high_th_ind_factor =
        get(config, "r_fake_signal_high_th_ind_factor", m_r_fake_signal_high_th_ind_factor);
    m_r_pad = get(config, "r_pad", m_r_pad);
    m_r_break_roi_loop = get(config, "r_break_roi_loop", m_r_break_roi_loop);
    // Optional per-plane overrides (arrays of size 3, indexed by plane/slot).
    // Absent => empty => the scalar knobs above apply to every plane.
    if (config.isMember("r_th_factor_planes")) {
        m_r_th_factor_planes.clear();
        for (auto v : config["r_th_factor_planes"]) m_r_th_factor_planes.push_back(v.asFloat());
    }
    if (config.isMember("r_pad_planes")) {
        m_r_pad_planes.clear();
        for (auto v : config["r_pad_planes"]) m_r_pad_planes.push_back(v.asInt());
    }
    if (config.isMember("r_break_roi_loop_planes")) {
        m_r_break_roi_loop_planes.clear();
        for (auto v : config["r_break_roi_loop_planes"]) m_r_break_roi_loop_planes.push_back(v.asInt());
    }
    m_r_erase_stale_contained = get(config, "r_erase_stale_contained", m_r_erase_stale_contained);
    m_r_th_peak = get(config, "r_th_peak", m_r_th_peak);
    m_r_sep_peak = get(config, "r_sep_peak", m_r_sep_peak);
    m_r_low_peak_sep_threshold_pre = get(config, "r_low_peak_sep_threshold_pre", m_r_low_peak_sep_threshold_pre);
    m_r_max_npeaks = get(config, "r_max_npeaks", m_r_max_npeaks);
    m_r_sigma = get(config, "r_sigma", m_r_sigma);
    m_r_th_percent = get(config, "r_th_percent", m_r_th_percent);

    m_ROI_tight_lf_filter = get(config, "ROI_tight_lf_filter", m_ROI_tight_lf_filter);
    m_ROI_tighter_lf_filter = get(config, "ROI_tighter_lf_filter", m_ROI_tighter_lf_filter);
    m_ROI_loose_lf_filter = get(config, "ROI_loose_lf_filter", m_ROI_loose_lf_filter);
    m_Gaus_wide_filter = get(config, "Gaus_wide_filter", m_Gaus_wide_filter);
    if (config.isMember("Wiener_tight_filters")) {
        m_Wiener_tight_filters.clear();
        for (auto name: config["Wiener_tight_filters"]) {
            m_Wiener_tight_filters.push_back(name.asString());
        }
    }
    if (config.isMember("Wiener_wide_filters")) {
        m_Wiener_wide_filters.clear();
        for (auto name: config["Wiener_wide_filters"]) {
            m_Wiener_wide_filters.push_back(name.asString());
        }
    }
    if (config.isMember("Wire_filters")) {
        m_Wire_filters.clear();
        for (auto name: config["Wire_filters"]) {
            m_Wire_filters.push_back(name.asString());
        }
    }

    if (config["process_planes"].isArray()) {
        m_process_planes.clear();
        for (auto jplane : config["process_planes"]) {
            m_process_planes.push_back(jplane.asInt());
        }
    }

    if (config.isMember("plane2layer")) {
        m_plane2layer.clear();
        for (auto jplane : config["plane2layer"]) {
            m_plane2layer.push_back(jplane.asInt());
        }
    }

    m_MP_feature_val_method = get(config, "MP_feature_val_method", m_MP_feature_val_method);

    m_charge_ch_offset = get(config, "charge_ch_offset", m_charge_ch_offset);

    if (config.isMember("filter_responses_tn")) {
        m_filter_resps_tn.clear();
        for (auto tn: config["filter_responses_tn"]) {
            m_filter_resps_tn.push_back(tn.asString());
        }
    }

    m_wiener_tag = get(config, "wiener_tag", m_wiener_tag);
    // m_wiener_threshold_tag = get(config, "wiener_threshold_tag", m_wiener_threshold_tag);
    if (! config["wiener_threshold_tag"].isNull()) {
        log->warn("The 'wiener_threshold_tag' is obsolete, thresholds in summary on 'wiener' tagged traces");
    }
    m_decon_charge_tag = get(config, "decon_charge_tag", m_decon_charge_tag);
    m_rawdecon_tag = get(config, "rawdecon_tag", m_rawdecon_tag);
    m_gauss_tag = get(config, "gauss_tag", m_gauss_tag);
    m_frame_tag = get(config, "frame_tag", m_frame_tag);

    m_use_roi_debug_mode = get(config, "use_roi_debug_mode", m_use_roi_debug_mode);
    m_dump_2d_spectra = get(config, "dump_2d_spectra", m_dump_2d_spectra);
    m_dump_2d_prefix = get(config, "dump_2d_prefix", m_dump_2d_prefix);
    m_save_negative_charge = get(config, "save_negative_charge", m_save_negative_charge);
    m_use_roi_refinement = get(config, "use_roi_refinement", m_use_roi_refinement);
    m_tight_lf_tag = get(config, "tight_lf_tag", m_tight_lf_tag);
    m_loose_lf_tag = get(config, "loose_lf_tag", m_loose_lf_tag);
    m_cleanup_roi_tag = get(config, "cleanup_roi_tag", m_cleanup_roi_tag);
    m_break_roi_loop1_tag = get(config, "break_roi_loop1_tag", m_break_roi_loop1_tag);
    m_break_roi_loop2_tag = get(config, "break_roi_loop2_tag", m_break_roi_loop2_tag);
    m_shrink_roi_tag = get(config, "shrink_roi_tag", m_shrink_roi_tag);
    m_extend_roi_tag = get(config, "extend_roi_tag", m_extend_roi_tag);

    m_use_multi_plane_protection = get<bool>(config, "use_multi_plane_protection", m_use_multi_plane_protection);
    m_do_not_mp_protect_traditional = get<bool>(config, "do_not_mp_protect_traditional", m_do_not_mp_protect_traditional);
    m_mp3_roi_tag = get(config, "mp3_roi_tag", m_mp3_roi_tag);
    m_mp2_roi_tag = get(config, "mp2_roi_tag", m_mp2_roi_tag);
    m_mp_th1 = get(config, "mp_th1", m_mp_th1);
    m_mp_th2 = get(config, "mp_th2", m_mp_th2);
    m_mp_tick_resolution = get(config, "mp_tick_resolution", m_mp_tick_resolution);
    
    if (config.isMember("nwires_separate_planes")) {
      for (auto vec : config["nwires_separate_planes"]) {
        m_nwires_separate_planes.emplace_back(std::vector<int>());
        for (auto vi : vec) {
          m_nwires_separate_planes.back().push_back(vi.asInt());
        }
      }
    }

    if (config.isMember("rebase_planes")) {
       m_rebase_planes.clear();
       for (auto jplane : config["rebase_planes"]) {
           m_rebase_planes.push_back(jplane.asInt());
       }
    }
    m_rebase_nbins = get(config, "rebase_nbins", m_rebase_nbins);
    {
        std::string method = get<std::string>(config, "rebase_method", "sigmask");
        if (method == "median") m_rebase_method = RB_MEDIAN;
        else if (method == "sigmask") m_rebase_method = RB_SIGMASK;
        else {
            // "mean" was removed: a signal pulse inside a window biases the
            // plain-mean anchor and tilts the whole channel.
            THROW(ValueError() << errmsg{"OmnibusSigProc: unknown rebase_method \"" + method +
                                         "\" (expect median|sigmask)"});
        }
    }
    m_rebase_nsigma = get(config, "rebase_nsigma", m_rebase_nsigma);

    m_isWrapped = get<bool>(config, "isWrapped", m_isWrapped);

    // this throws if not found
    m_anode = Factory::find_tn<IAnodePlane>(m_anode_tn);

    //
    m_elecresponse = Factory::find_tn<IWaveform>(m_elecresponse_tn);

    // Build up the channel map.  The OSP channel must run contiguously
    // first up the U, then V, then W "wires".  Ie, face-major order,
    // but we have plane-major order so make a temporary collection.
    IChannel::vector plane_channels[3];
    std::stringstream ss;
    ss << "config: internal channel map for tags: gauss:\"" << m_gauss_tag << "\", wiener:\"" << m_wiener_tag
       << "\", frame:\"" << m_frame_tag << "\"\n";

    // fixme: this loop is now available as Aux::plane_channels()
    for (auto face : m_anode->faces()) {
        if (!face) {   // A null face means one sided AnodePlane.
            continue;  // Can be "back" or "front" face.
        }
        for (auto plane : face->planes()) {
            int plane_index = plane->planeid().index();
            // Remap plane layer if necessary (default: 0,1,2), see:
            // https://github.com/WireCell/wire-cell-toolkit/issues/322
            int layer_index = m_plane2layer[plane_index];
            auto& pchans = plane_channels[layer_index];
            // auto& pchans = plane_channels[plane_index];
           
            // These IChannel vectors are ordered in same order as wire-in-plane.
            const auto& ichans = plane->channels();
            // Append
            pchans.reserve(pchans.size() + ichans.size());
            pchans.insert(pchans.end(), ichans.begin(), ichans.end());
            ss << "\tpind" << plane_index << " "
               << "lind" << layer_index << " "
               << "aid" << m_anode->ident() << " "
               << "fid" << face->ident() << " "
               << "pid" << plane->ident() << " "
               << "cid" << ichans.front()->ident() << " -> cid" << ichans.back()->ident() << ", "
               << "cind" << ichans.front()->index() << " -> cind" << ichans.back()->index() << ", "
               << "(n=" << pchans.size() << ")\n";
        }
    }
    log->debug(ss.str());

    int osp_channel_number = 0;
    for (int iplane = 0; iplane < 3; ++iplane) {
        m_nwires[iplane] = plane_channels[iplane].size();
        int osp_wire_number = 0;
        // note the order here is the IChannel::index or Wire Attachment Number
        for (auto ichan : plane_channels[iplane]) {
            const int wct_chan_ident = ichan->ident();
            OspChan och(osp_channel_number, osp_wire_number, iplane, wct_chan_ident);
            // std::cout << "[hyu1]chmap: " << wct_chan_ident << " " << iplane << " " << osp_channel_number << " " <<
            // osp_wire_number << std::endl;
            m_roi_ch_ch_ident[osp_channel_number] = wct_chan_ident;
            m_channel_map[wct_chan_ident] = och;     // we could save some space by storing
            m_channel_range[iplane].push_back(och);  // wct ident here instead of a whole och.
            ++osp_wire_number;
            ++osp_channel_number;
        }
    }
}

WireCell::Configuration OmnibusSigProc::default_configuration() const
{
    Configuration cfg;
    cfg["anode"] = m_anode_tn;
    cfg["dft"] = "FftwDFT";     // type-name for the DFT to use
    cfg["use_real_dft"] = m_use_real_dft;
    cfg["verbose"] = 0;         // larger is more more logging 
    cfg["ftoffset"] = m_fine_time_offset;
    cfg["ctoffset"] = m_coarse_time_offset;
    // cfg["nticks"] = m_nticks;
    // cfg["period"] = m_period;

    //cfg["fft_flag"] = m_fft_flag;
    cfg["fft_flag"] = 0;

    cfg["elecresponse"] = m_elecresponse_tn;
    cfg["gain"] = m_gain;
    cfg["shaping"] = m_shaping_time;
    cfg["inter_gain"] = m_inter_gain;
    cfg["ADC_mV"] = m_ADC_mV;

    cfg["per_chan_resp"] = m_per_chan_resp;
    cfg["field_response"] = m_field_response;

    cfg["troi_ind_th_factor"] = m_th_factor_ind;
    cfg["troi_col_th_factor"] = m_th_factor_col;
    cfg["roi_mad_rms"] = m_roi_mad_rms;
    cfg["troi_pad"] = m_pad;
    cfg["troi_asy"] = m_asy;
    cfg["lroi_rebin"] = m_rebin;
    cfg["lroi_th_factor"] = m_l_factor;
    cfg["lroi_max_th"] = m_l_max_th;
    cfg["lroi_th_factor1"] = m_l_factor1;
    cfg["lroi_short_length"] = m_l_short_length;
    cfg["lroi_jump_one_bin"] = m_l_jump_one_bin;

    cfg["r_th_factor"] = m_r_th_factor;
    cfg["r_fake_signal_low_th"] = m_r_fake_signal_low_th;
    cfg["r_fake_signal_high_th"] = m_r_fake_signal_high_th;
    cfg["r_fake_signal_low_th_ind_factor"] = m_r_fake_signal_low_th_ind_factor;
    cfg["r_fake_signal_high_th_ind_factor"] = m_r_fake_signal_high_th_ind_factor;
    cfg["r_pad"] = m_r_pad;
    cfg["r_break_roi_loop"] = m_r_break_roi_loop;
    cfg["r_erase_stale_contained"] = m_r_erase_stale_contained;
    cfg["r_th_peak"] = m_r_th_peak;
    cfg["r_sep_peak"] = m_r_sep_peak;
    cfg["r_low_peak_sep_threshold_pre"] = m_r_low_peak_sep_threshold_pre;
    cfg["r_max_npeaks"] = m_r_max_npeaks;
    cfg["r_sigma"] = m_r_sigma;
    cfg["r_th_percent"] = m_r_th_percent;

    cfg["ROI_tight_lf_filter"] = m_ROI_tight_lf_filter;
    cfg["ROI_tighter_lf_filter"] = m_ROI_tighter_lf_filter;
    cfg["ROI_loose_lf_filter"] = m_ROI_loose_lf_filter;
    cfg["Gaus_wide_filter"] = m_Gaus_wide_filter;

    // cfg["process_planes"] = Json::arrayValue;

    // fixme: unused?
    cfg["charge_ch_offset"] = m_charge_ch_offset;

    cfg["wiener_tag"] = m_wiener_tag;
    // cfg["wiener_threshold_tag"] = m_wiener_threshold_tag;
    cfg["decon_charge_tag"] = m_decon_charge_tag;
    cfg["rawdecon_tag"] = m_rawdecon_tag;
    cfg["gauss_tag"] = m_gauss_tag;
    cfg["frame_tag"] = m_frame_tag;

    cfg["use_roi_debug_mode"] = m_use_roi_debug_mode;  // default false
    cfg["use_roi_refinement"] = m_use_roi_refinement;  // default true
    cfg["tight_lf_tag"] = m_tight_lf_tag;
    cfg["loose_lf_tag"] = m_loose_lf_tag;
    cfg["cleanup_roi_tag"] = m_cleanup_roi_tag;
    cfg["break_roi_loop1_tag"] = m_break_roi_loop1_tag;
    cfg["break_roi_loop2_tag"] = m_break_roi_loop2_tag;
    cfg["shrink_roi_tag"] = m_shrink_roi_tag;
    cfg["extend_roi_tag"] = m_extend_roi_tag;

    cfg["use_multi_plane_protection"] = m_use_multi_plane_protection;  // default false
    cfg["mp3_roi_tag"] = m_mp3_roi_tag;
    cfg["mp2_roi_tag"] = m_mp2_roi_tag;
    cfg["mp_th1"] = m_mp_th1;
    cfg["mp_th2"] = m_mp_th2;
    cfg["mp_tick_resolution"] = m_mp_tick_resolution;
    
    cfg["rebase_nbins"] = m_rebase_nbins;
    cfg["rebase_method"] = "sigmask";  // median|sigmask
    cfg["rebase_nsigma"] = m_rebase_nsigma;

    cfg["isWrapped"] = m_isWrapped;  // default false

    cfg["sparse"] = false;

    return cfg;
}

void OmnibusSigProc::load_data(const input_pointer& in, int plane)
{
    m_r_data[plane] = Array::array_xxf::Zero(m_fft_nwires[plane], m_fft_nticks);
    // for (int i = 0; i < m_r_data[plane].rows(); ++i) {
    //     for (int j = 0; j < m_r_data[plane].cols(); ++j) {
    //         m_r_data[plane](i, j) = 7370;
    //     }
    // }

    auto traces = in->traces();

    auto& bad = m_wanmm["bad"];
    int nbad = 0;

    for (auto trace : *traces.get()) {
        int wct_channel_ident = trace->channel();
        OspChan och = m_channel_map[wct_channel_ident];
        if (plane != och.plane) {
            continue;  // we'll catch it in another call to load_data
        }

        // fixme: this code uses tbin() but other places in this file will barf if tbin!=0.
        int tbin = trace->tbin();
        auto const& charges = trace->charge();
        const int ntbins = std::min((int) charges.size(), m_nticks);
        for (int qind = 0; qind < ntbins; ++qind) {
            const float q = charges[qind];
            m_r_data[plane](och.wire + m_pad_nwires[plane], tbin + qind) = q;
        }

        // ensure dead channels are indeed dead ...
        auto const& badch = bad.find(och.channel);
        if (badch == bad.end()) {
            continue;
        }

        auto const& binranges = badch->second;
        for (auto const& br : binranges) {
            ++nbad;
            for (int i = br.first; i != br.second; ++i) {
                m_r_data[plane](och.wire + m_pad_nwires[plane], i) = 0;
            }
        }
    }
    //rebase for this plane
    if (std::find(m_rebase_planes.begin(), m_rebase_planes.end(), plane) != m_rebase_planes.end()) {
        log->debug("rebase_waveform for plane {} with m_rebase_nbins = {} method = {} (0=median,1=sigmask)",
                   plane, m_rebase_nbins, (int) m_rebase_method);
        auto m_r_data_ref = m_r_data[plane].block(0, 0, m_r_data[plane].rows(), m_nticks);
        rebase_waveform(m_r_data_ref,m_rebase_nbins);
    }

    log->debug("call={} load plane index: {}, ntraces={}, input bad regions: {}",
               m_count, plane, traces->size(), nbad);
    check_data(plane, "load data");
}

// used in sparsifying below.  Could use C++17 lambdas....
static bool ispositive(float x) { return x > 0.0; }
static bool isZero(float x) { return x == 0.0; }

void OmnibusSigProc::check_data(int iplane, const std::string& loglabel)
{
    if (!m_verbose) { return; }

    std::stringstream ss;
    auto& arr = m_r_data[iplane];
    
    log->debug("data: plane={}, sum={}, mean={}, min={}, max={} \"{}\"",
               iplane,
               arr.sum(), arr.mean(), arr.minCoeff(), arr.maxCoeff(), 
               loglabel);
}

void OmnibusSigProc::save_data(
    ITrace::vector& itraces,
    IFrame::trace_list_t& indices,
    int plane,
    const std::vector<float>& perwire_rmses,
    IFrame::trace_summary_t& threshold,
    const std::string& loglabel,
    const bool save_negative_charge)
{
    check_data(plane, loglabel + " before save");

    // reuse this temporary vector to hold charge for a channel.
    ITrace::ChargeSequence charge(m_nticks, 0.0);

    double qloss = 0.0;
    double qtot = 0.0;
    for (auto och : m_channel_range[plane]) {  // ordered by osp channel

        // Post process: zero out any negative signal and that from "bad" channels.
        // fixme: better if we move this outside of save_data().
        for (int itick = 0; itick != m_nticks; itick++) {
            const float q = m_r_data[plane](och.wire, itick);
            // charge.at(itick) = q > 0.0 ? q : 0.0;
            // charge.at(itick) = q ;
            if (save_negative_charge) {
                charge.at(itick) = q;  // debug mode: save all decons
            }
            else {              // nominal: threshold at zero.
                if (q > 0.0) {
                    charge.at(itick) = q;
                }
                else {
                    charge.at(itick) = 0.0;
                    qloss += q;
                }
            }
        }
        {
            auto& bad = m_wanmm["bad"];
            auto badit = bad.find(och.channel);
            if (badit != bad.end()) {
                for (auto bad : badit->second) {
                    for (int itick = bad.first; itick < bad.second; ++itick) {
                        qloss += charge.at(itick);
                        charge.at(itick) = 0.0;
                    }
                }
            }
        }

        // debug
        for (int j = 0; j != m_nticks; j++) {
            qtot += charge.at(j);
        }

        const float thresh = perwire_rmses[och.wire];

        // actually save out
        if (m_sparse) {
            // Save waveform sparsely by finding contiguous, positive samples.
            std::vector<float>::const_iterator beg = charge.begin(), end = charge.end();
            auto i1 = std::find_if(beg, end, ispositive);  // first start
            while (i1 != end) {
                // stop at next zero or end and make little temp vector
                auto i2 = std::find_if(i1, end, isZero);
                const std::vector<float> q(i1, i2);

                // save out
                const int tbin = i1 - beg;
                auto trace = new Aux::SimpleTrace(och.ident, tbin, q);
                const size_t trace_index = itraces.size();
                indices.push_back(trace_index);
                itraces.push_back(ITrace::pointer(trace));
                threshold.push_back(thresh);

                // find start for next loop
                i1 = std::find_if(i2, end, ispositive);
            }
        }
        else {
            // Save the waveform densely, including zeros.
            auto trace = new Aux::SimpleTrace(och.ident, 0, charge);
            const size_t trace_index = itraces.size();
            indices.push_back(trace_index);
            itraces.push_back(ITrace::pointer(trace));
            threshold.push_back(thresh);
        }
    }

    // debug
    if (indices.empty()) {
        log->debug("call={} {} save plane index: {} empty",
                   m_count, loglabel, plane);
    }
    else {
        log->debug("call={} save plane index: {}, Qtot={} Qloss={}, "
                   "{} indices spanning [{},{}] \"{}\"",
                   m_count, plane, qtot, qloss,
                   indices.size(), indices.front(), indices.back(),
                   loglabel);
    }
    check_data(plane, loglabel + " after save");
}

// save ROI into the out frame
void OmnibusSigProc::save_roi(ITrace::vector& itraces, IFrame::trace_list_t& indices, int plane,
                              std::vector<std::list<SignalROI*>>& roi_channel_list)
{
    // reuse this temporary vector to hold charge for a channel.
    ITrace::ChargeSequence charge(m_nticks, 0.0);

    for (auto och : m_channel_range[plane]) {  // ordered by osp channel

        // std::cout << "[wgu] wire: " << och.wire << " roi_channel_list.size(): " << roi_channel_list.size() <<
        // std::endl;

        std::fill(charge.begin(), charge.end(), 0);

        // for (auto it = roi_channel_list.at(och.wire).begin(); it!= roi_channel_list.at(och.wire).end(); it++){
        //   SignalROI *roi =  *it;
        //   int start = roi->get_start_bin();
        //   int end = roi->get_end_bin();
        //   std::cout << "[wgu] wire: " << och.wire << " ROI: " << start << " " << end << " channel: " <<
        //   roi->get_chid() << " plane: " << roi->get_plane() << std::endl;
        // }

        int prev_roi_end = -1;
        for (auto signal_roi : roi_channel_list.at(och.wire)) {
            int start = signal_roi->get_start_bin();
            int end = signal_roi->get_end_bin();
            // if (och.wire==732)
            //   std::cout << "[wgu] OmnibusSigProc::save_roi() wire: " << och.wire << " channel: " << och.channel << "
            //   ROI: " << start << " " << end << " channel: " << signal_roi->get_chid() << " plane: " <<
            //   signal_roi->get_plane() << " max height: " << signal_roi->get_max_height() <<  std::endl;
            if (start < 0 or end < 0) continue;
            for (int i = start; i <= end; i++) {
                if (i - prev_roi_end < 2) continue;  // skip one bin for visibility of two adjacent ROIs
                // charge.at(i) = 10.;                  // arbitary constant number for ROI display
                charge.at(i) = signal_roi->get_contents().at(i-start); // use actual content
            }
            prev_roi_end = end;
        }

        {
            auto& bad = m_wanmm["bad"];
            auto badit = bad.find(och.channel);
            if (badit != bad.end()) {
                for (auto bad : badit->second) {
                    for (int itick = bad.first; itick < bad.second; ++itick) {
                        charge.at(itick) = 0.0;
                    }
                }
            }
        }

        // actually save out
        if (m_sparse) {
            // Save waveform sparsely by finding contiguous, positive samples.
            std::vector<float>::const_iterator beg = charge.begin(), end = charge.end();
            auto i1 = std::find_if(beg, end, ispositive);  // first start
            while (i1 != end) {
                // stop at next zero or end and make little temp vector
                auto i2 = std::find_if(i1, end, isZero);
                const std::vector<float> q(i1, i2);

                // save out
                const int tbin = i1 - beg;
                auto trace = new Aux::SimpleTrace(och.ident, tbin, q);
                const size_t trace_index = itraces.size();
                indices.push_back(trace_index);
                itraces.push_back(ITrace::pointer(trace));
                // if (och.wire==67) std::cout << "[wgu] och channel: " << och.channel << " wire: " << och.wire << "
                // plane: " << och.plane << " ident: " << och.ident << " tbin: " << tbin << " len: " << i2-i1 <<
                // std::endl;

                // find start for next loop
                i1 = std::find_if(i2, end, ispositive);
            }
        }
        else {
            // Save the waveform densely, including zeros.
            auto trace = new Aux::SimpleTrace(och.ident, 0, charge);
            const size_t trace_index = itraces.size();
            indices.push_back(trace_index);
            itraces.push_back(ITrace::pointer(trace));
        }
    }
}

void OmnibusSigProc::save_ext_roi(ITrace::vector& itraces, IFrame::trace_list_t& indices, int plane,
                                  std::vector<std::list<SignalROI*>>& roi_channel_list)
{
    // reuse this temporary vector to hold charge for a channel.
    ITrace::ChargeSequence charge(m_nticks, 0.0);

    for (auto och : m_channel_range[plane]) {  // ordered by osp channel

        // std::cout << "[wgu] wire: " << och.wire << " roi_channel_list.size(): " << roi_channel_list.size() <<
        // std::endl;

        std::fill(charge.begin(), charge.end(), 0);

        // for (auto it = roi_channel_list.at(och.wire).begin(); it!= roi_channel_list.at(och.wire).end(); it++){
        //   SignalROI *roi =  *it;
        //   int start = roi->get_start_bin();
        //   int end = roi->get_end_bin();
        //   std::cout << "[wgu] wire: " << och.wire << " ROI: " << start << " " << end << " channel: " <<
        //   roi->get_chid() << " plane: " << roi->get_plane() << std::endl;
        // }

        int prev_roi_end = -1;
        for (auto signal_roi : roi_channel_list.at(och.wire)) {
            int start = signal_roi->get_ext_start_bin();
            int end = signal_roi->get_ext_end_bin();
            // if (och.wire==732)
            //   std::cout << "[wgu] OmnibusSigProc::save_roi() wire: " << och.wire << " channel: " << och.channel << "
            //   ROI: " << start << " " << end << " channel: " << signal_roi->get_chid() << " plane: " <<
            //   signal_roi->get_plane() << " max height: " << signal_roi->get_max_height() <<  std::endl;
            if (start < 0 or end < 0) continue;
            for (int i = start; i <= end; i++) {
                if (i - prev_roi_end < 2) continue;  // skip one bin for visibility of two adjacent ROIs
                charge.at(i) = 10.;                  // arbitary constant number for ROI display
            }
            prev_roi_end = end;
        }

        {
            auto& bad = m_wanmm["bad"];
            auto badit = bad.find(och.channel);
            if (badit != bad.end()) {
                for (auto bad : badit->second) {
                    for (int itick = bad.first; itick < bad.second; ++itick) {
                        charge.at(itick) = 0.0;
                    }
                }
            }
        }

        // actually save out
        if (m_sparse) {
            // Save waveform sparsely by finding contiguous, positive samples.
            std::vector<float>::const_iterator beg = charge.begin(), end = charge.end();
            auto i1 = std::find_if(beg, end, ispositive);  // first start
            while (i1 != end) {
                // stop at next zero or end and make little temp vector
                auto i2 = std::find_if(i1, end, isZero);
                const std::vector<float> q(i1, i2);

                // save out
                const int tbin = i1 - beg;
                auto trace = new Aux::SimpleTrace(och.ident, tbin, q);
                const size_t trace_index = itraces.size();
                indices.push_back(trace_index);
                itraces.push_back(ITrace::pointer(trace));
                // if (och.wire==67) std::cout << "[wgu] och channel: " << och.channel << " wire: " << och.wire << "
                // plane: " << och.plane << " ident: " << och.ident << " tbin: " << tbin << " len: " << i2-i1 <<
                // std::endl;

                // find start for next loop
                i1 = std::find_if(i2, end, ispositive);
            }
        }
        else {
            // Save the waveform densely, including zeros.
            auto trace = new Aux::SimpleTrace(och.ident, 0, charge);
            const size_t trace_index = itraces.size();
            indices.push_back(trace_index);
            itraces.push_back(ITrace::pointer(trace));
        }
    }
}

// save Multi-Plane ROI into the out frame (set use_roi_debug_mode=true)
// mp_rois: osp-chid, start -> start, end
void OmnibusSigProc::save_mproi(ITrace::vector& itraces, IFrame::trace_list_t& indices, int plane,
                                const std::multimap<std::pair<int, int>, std::pair<int, int>> &mp_rois)
{
    // Process the mp_roi map. Turn it into a map of channel -> List of (start, end). Allows much more efficient access
    std::map<int, std::vector<std::pair<int, int>>> channel_to_mproi;
    for (auto signal_roi : mp_rois) channel_to_mproi[signal_roi.first.first].push_back(signal_roi.second);

    // reuse this temporary vector to hold charge for a channel.
    ITrace::ChargeSequence charge(m_nticks, 0.0);

    for (auto och : m_channel_range[plane]) {  // ordered by osp channel

        std::fill(charge.begin(), charge.end(), 0);

        for (auto signal_roi : channel_to_mproi[och.channel]) {
            int start = signal_roi.first;
            int end = signal_roi.second;
            // end is should be included but not larger than m_nticks
            for (int i = start; i <= end && i < m_nticks; i++) {
                charge.at(i) = 4000.;  // arbitary constant number for ROI display
            }
        }

        {
            auto& bad = m_wanmm["bad"];
            auto badit = bad.find(och.channel);
            if (badit != bad.end()) {
                for (auto bad : badit->second) {
                    for (int itick = bad.first; itick < bad.second; ++itick) {
                        charge.at(itick) = 0.0;
                    }
                }
            }
        }

        // actually save out
        if (m_sparse) {
            // Save waveform sparsely by finding contiguous, positive samples.
            std::vector<float>::const_iterator beg = charge.begin(), end = charge.end();
            auto i1 = std::find_if(beg, end, ispositive);  // first start
            while (i1 != end) {
                // stop at next zero or end and make little temp vector
                auto i2 = std::find_if(i1, end, isZero);
                const std::vector<float> q(i1, i2);

                // save out
                const int tbin = i1 - beg;
                auto trace = new Aux::SimpleTrace(och.ident, tbin, q);
                const size_t trace_index = itraces.size();
                indices.push_back(trace_index);
                itraces.push_back(ITrace::pointer(trace));

                // find start for next loop
                i1 = std::find_if(i2, end, ispositive);
            }
        }
        else {
            // Save the waveform densely, including zeros.
            auto trace = new Aux::SimpleTrace(och.ident, 0, charge);
            const size_t trace_index = itraces.size();
            indices.push_back(trace_index);
            itraces.push_back(ITrace::pointer(trace));
        }
    }
}

void OmnibusSigProc::init_overall_response(IFrame::pointer frame)
{
    // Fixme: this should be moved into configure()
    auto ifr = Factory::find_tn<IFieldResponse>(m_field_response);
    // Get full, "fine-grained" field responses defined at impact
    // positions.
    Response::Schema::FieldResponse fr = ifr->field_response();

    // Make a new data set which is the average FR
    Response::Schema::FieldResponse fravg = Response::wire_region_average(fr);

    m_period = frame->tick();
    {
        std::vector<int> tbins;
        for (auto trace : *frame->traces()) {
            const int tbin = trace->tbin();
            const int nbins = trace->charge().size();
            tbins.push_back(tbin);
            tbins.push_back(tbin + nbins);
        }
        auto mme = std::minmax_element(tbins.begin(), tbins.end());
        int tbinmin = *mme.first;
        int tbinmax = *mme.second;
        m_nticks = tbinmax - tbinmin;
        log->debug("call={} init nticks={} tbinmin={} tbinmax={}", m_count, m_nticks, tbinmin, tbinmax);

        if (m_fft_flag == 0) {
            m_fft_nticks = m_nticks+fravg.planes[0].paths[0].current.size()/5;
            log->debug("call={} init enlarge window from {} to {}", m_count, m_nticks, m_fft_nticks);
        }
        else {
            m_fft_nticks = fft_best_length(m_nticks, false);
            log->debug("call={} using fft_best_length init enlarge window from {} to {}", m_count, m_nticks, m_fft_nticks);
        }
        //

        m_pad_nticks = m_fft_nticks - m_nticks;
    }

    for (int i = 0; i != 3; i++) {
        //
        if (m_fft_flag == 0) {
            m_fft_nwires[i] = m_nwires[i] + fravg.planes[0].paths.size() - 1;
            log->debug("call={} init enlarge wire number in plane {} from {} to {}",
                       m_count, i, m_nwires[i],
                       m_fft_nwires[i]);
        }
        else {
            m_fft_nwires[i] = fft_best_length(m_nwires[i] + fravg.planes[0].paths.size() - 1, true);
            log->debug("call={} using fft_best_length init enlarge wire number in plane {} from {} to {}",
                       m_count, i, m_nwires[i],
                       m_fft_nwires[i]);
        }
        m_pad_nwires[i] = (m_fft_nwires[i] - m_nwires[i]) / 2;
    }

    // since we only do FFT along time, no need to change dimension for wire ...
    //
    // Linear-conv fix: the FFT-based FR × ER multiply below is a CIRCULAR
    // convolution on this window.  Without padding, the linear-conv length
    // (FR_len + ER_len - 1, e.g. 1325 + ~200 - 1 = 1524 for PDVD V plane on
    // the top CRP) can exceed the window length (= fft_best_length(FR_len) =
    // 1331 for PDVD), so the tail of the linear conv wraps around to the
    // start of the window.  For ERs with a sharp cutoff (the PD-VD top JSON
    // ER ends abruptly at 20 µs) the wraparound destructively interferes at
    // the V crosshair (k_wire ≈ -0.16, f_time ≈ 0.0019 MHz) and creates a
    // spurious ~28× deepening of the response notch there.  Doubling the
    // FFT length gives a comfortable margin for the linear conv: the FR + ER
    // tail fits without wrapping.  For PDVD this gives fine_nticks ≈ 2662.
    // Cost: 2× memory + ~2× FFT cost for this build-once response array.
    // See DNN_ROI_SP/docs/vplane_low_freq_pole.md ("Identification — Fix 2").
    const size_t fine_nticks_orig = fft_best_length(fravg.planes[0].paths[0].current.size());
    const size_t fine_nticks = fft_best_length(2 * fine_nticks_orig);
    int fine_nwires = fravg.planes[0].paths.size();
    m_avg_response_nwires = fine_nwires;

    WireCell::Waveform::compseq_t elec;
    WireCell::Binning tbins(fine_nticks, 0, fine_nticks * fravg.period);
    // Response::ColdElec ce(m_gain, m_shaping_time);
    // auto ewave = ce.generate(tbins);
    auto ewave = (*m_elecresponse).waveform_samples(tbins);
    Waveform::scale(ewave, m_inter_gain * m_ADC_mV * (-1));
    elec = dft_fwd_r2c(ewave);

    std::complex<float> fine_period(fravg.period, 0);

    Waveform::realseq_t wfs(m_fft_nticks);
    Waveform::realseq_t ctbins(m_fft_nticks);
    for (int i = 0; i != m_fft_nticks; i++) {
        ctbins.at(i) = i * m_period;
    }

    Waveform::realseq_t ftbins(fine_nticks);
    for (size_t i = 0; i != fine_nticks; i++) {
        ftbins.at(i) = i * fravg.period;
    }

    // clear the overall response
    for (int i = 0; i != 3; i++) {
        overall_resp[i].clear();
    }

    m_intrinsic_time_offset = fr.origin / fr.speed;

    // Convert each average FR to a 2D array
    for (int iplane = 0; iplane < 3; ++iplane) {
        int ilayer = m_plane2layer[iplane]; // Remap plane layer if necessary (default: 0,1,2), see:
                                            // https://github.com/WireCell/wire-cell-toolkit/issues/322
        auto arr = Response::as_array(fravg.planes[ilayer], fine_nwires, fine_nticks);

        int nrows = 0;
        int ncols = 0;

        // do FFT for response ...
        {
            Array::array_xxc c_data = dft_fwd_r2c(arr, 1);

            nrows = c_data.rows();
            ncols = c_data.cols();

            for (int irow = 0; irow < nrows; ++irow) {
                for (int icol = 0; icol < ncols; ++icol) {
                    c_data(irow, icol) = c_data(irow, icol) * elec.at(icol) * fine_period;
                }
            }

            arr = dft_inv_c2r(c_data, 1);
        }

        // figure out how to do fine ... shift (good ...)
        int fine_time_shift = m_fine_time_offset / fravg.period;
        if (fine_time_shift > 0) {
            Array::array_xxf arr1(nrows, ncols - fine_time_shift);
            arr1 = arr.block(0, 0, nrows, ncols - fine_time_shift);
            Array::array_xxf arr2(nrows, fine_time_shift);
            arr2 = arr.block(0, ncols - fine_time_shift, nrows, fine_time_shift);
            arr.block(0, 0, nrows, fine_time_shift) = arr2;
            arr.block(0, fine_time_shift, nrows, ncols - fine_time_shift) = arr1;

            // Array::array_xxf arr1(nrows,fine_time_shift);
            // arr1 = arr.block(0,0,nrows,fine_time_shift);
            // Array::array_xxf arr2(nrows,ncols-fine_time_shift);
            // arr2 = arr.block(0,fine_time_shift,nrows,ncols-fine_time_shift);
            // arr.block(0,0,nrows,ncols-fine_time_shift) = arr2;
            // arr.block(0,ncols-fine_time_shift,nrows,fine_time_shift) = arr1;
        }

        // Redigitize from the fine (FR period) grid onto the SP tick grid via
        // textbook linear interpolation.  This restores the original toolkit
        // author's intent (a linear-interp recipe whose two weights had been
        // accidentally swapped, producing the picked-sample pattern
        // arr[1, 4, 9, 14, ...] at integer ratio 5 which collapsed the V-plane
        // response at the crosshair).  Now that the FR × ER multiply above is
        // a true LINEAR convolution (fine_nticks padded to 2× orig), the
        // decimation method matters only ~0.03% at the V crosshair (verified
        // in DNN_ROI_SP/simulation/test_decim_choice.py: orig / corrected /
        // offset_0 / boxcar all agree to 4 digits under linear_conv=True).
        //
        // At integer ratio R = m_period / fravg.period (= 5 for PDVD), this
        // reduces to wfs[i] = arr(irow, i*R) -- direct subsample at the start
        // of each SP tick.  At non-integer ratios it linearly interpolates
        // between the two surrounding fine-grid samples.
        //
        // TIME-ORIGIN NOTE: the previous boxcar fix at this site was a
        // (1/R) * Σ arr[i*R : (i+1)*R] -- equivalent to a 5-tap moving-average
        // FIR with linear-phase delay of (R-1)/2 = 2 fine ticks = +200 ns
        // (PDVD).  The textbook linear-interp below has no delay (wfs[0] =
        // arr(irow, 0) sits at t = 0 ns, matching the FR's own time origin).
        // This is a -200 ns shift in c_resp relative to the prior boxcar
        // commit; equivalently the deconvolved waveform shifts +200 ns later.
        // Any downstream tick-alignment calibration that was tuned against
        // the boxcar's effective +200 ns delay may need to be revisited.
        for (int irow = 0; irow < fine_nwires; ++irow) {
            for (int i = 0; i != m_fft_nticks; ++i) {
                const double ctime = i * m_period;
                const double fidx = ctime / fravg.period;
                const int j_lo = (int)std::floor(fidx);
                const double frac = fidx - j_lo;             // [0, 1)
                const int j_hi = j_lo + 1;
                const double v_lo = (j_lo >= 0 && j_lo < (int)fine_nticks)
                                    ? arr(irow, j_lo) : 0.0;
                const double v_hi = (j_hi >= 0 && j_hi < (int)fine_nticks)
                                    ? arr(irow, j_hi) : 0.0;
                wfs.at(i) = (1.0 - frac) * v_lo + frac * v_hi;
            }

            overall_resp[iplane].push_back(wfs);
        }  // loop inside wire ...

        // calculated the wire shift ...
        m_wire_shift[iplane] = (int(overall_resp[iplane].size()) - 1) / 2;

    }  //  loop over plane
}

void OmnibusSigProc::restore_baseline(Array::array_xxf& arr)
{
    int nempty=0;
    int nnonfinite=0;
    for (int i = 0; i != arr.rows(); i++) {
        Waveform::realseq_t signal(arr.cols());
        int ncount = 0;
        for (int j = 0; j != arr.cols(); j++) {
            const float val = arr(i, j);
            if (val == 0) {
                continue;
            }
            // Defense-in-depth: a NaN/Inf sample would make the median below
            // NaN, the |x-baseline|<500 cut would then reject every sample and
            // Waveform::median() would be called on an empty vector, throwing
            // "empty waveform" (issue #491).  Drop non-finite samples and zero
            // them in place so they poison neither the baseline nor downstream.
            if (!std::isfinite(val)) {
                ++nnonfinite;
                arr(i, j) = 0;
                continue;
            }
            signal.at(ncount) = val;
            ncount++;
        }
        if (!ncount) {
            ++nempty;
            continue;
        }
        signal.resize(ncount);
        //std::cout << "Restoring baseline 1: " << signal.size() << std::endl;
        float baseline = WireCell::Waveform::median(signal);

        //std::cout << "Baseline 1: " << baseline << std::endl;

        Waveform::realseq_t temp_signal(ncount);
        int ncount2 = 0;
        for (size_t j = 0; j != signal.size(); j++) {
            if (fabs(signal.at(j) - baseline) < 500) {
                temp_signal.at(ncount2) = signal.at(j);
                ncount2++;
            }
        }
        temp_signal.resize(ncount2);
        //std::cout << "Restoring baseline 2: " << temp_signal.size() << std::endl;

        // Guard against an empty second-pass selection: keep the first-pass
        // baseline rather than calling median() on an empty vector.
        if (ncount2) {
            baseline = WireCell::Waveform::median(temp_signal);
        }
        //std::cout << "Baseline 2: " << baseline << std::endl;

        for (int j = 0; j != arr.cols(); j++) {
            if (arr(i, j) != 0) arr(i, j) -= baseline;
        }
    }
    if (nnonfinite) {
        log->warn("restore_baseline: zeroed {} non-finite (NaN/Inf) samples out of size=({},{})",
                  nnonfinite, arr.rows(), arr.cols());
    }
    if (nempty) {
        log->debug("{} empty rows out of size=({},{})",
                   nempty, arr.rows(), arr.cols());
    }
}


void OmnibusSigProc::rebase_waveform(Eigen::Ref<Array::array_xxf> arr,const int& n_bins)
{
    	for (int i = 0; i != arr.rows(); ++i) {
            Waveform::realseq_t signal(arr.cols());
            int ncount = 0;
            for (int j = 0; j != arr.cols(); ++j) {
                signal.at(ncount) = arr(i, j);
                ncount++;
            }

            signal.resize(ncount);

            // Estimate the baseline anchors of the first/last n_bins windows
            // and the (mean) time at which each anchor sits.  Both methods
            // are signal-safe against large peaks inside the windows; the
            // historical plain-mean anchor was removed for being biased by
            // any in-window signal.
            double t1 = n_bins/2.0;
            double t2 = m_nticks - n_bins/2.0;
            float front_base = 0;
            float back_base = 0;

            if (m_rebase_method == RB_SIGMASK) {
                // robust per-row scale from 16/50/84 percentiles (signal
                // occupies few samples so it barely moves the percentiles)
                const float p16 = WireCell::Waveform::percentile_binned(signal, 0.5 - 0.34);
                const float p50 = WireCell::Waveform::percentile_binned(signal, 0.5);
                const float p84 = WireCell::Waveform::percentile_binned(signal, 0.5 + 0.34);
                // sigma = the cleaner (smaller) half-spread.  One-sided signal
                // inflates only its own side, so min() stays a noise-only scale
                // and the mask stays tight under a long bright pulse; a
                // symmetric RMS of both half-spreads would be inflated there
                // and let the signal bias the anchor (an over-subtraction that
                // drove prolonged collection tails negative before decon).
                const float sigma = std::min(p84 - p50, p50 - p16);
                const float cut = m_rebase_nsigma * sigma;
                const int min_count = n_bins / 4;

                // mean of non-signal samples in a window, widening the window
                // inward (2x, 4x) when signal leaves too few clean samples.
                // front: j0=0 going forward; back: j0=m_nticks-1 going backward.
                auto masked_anchor = [&](int j0, int dir, double& tout) {
                    for (int widen = 1; widen <= 4; widen *= 2) {
                        const int nwin = std::min(n_bins * widen, m_nticks);
                        double sum = 0, tsum = 0;
                        int count = 0;
                        for (int k = 0; k < nwin; ++k) {
                            const int j = j0 + dir * k;
                            const float v = signal.at(j);
                            if (fabs(v - p50) < cut) {
                                sum += v;
                                tsum += j;
                                count++;
                            }
                        }
                        if (count >= min_count || nwin == m_nticks) {
                            if (count > 0) {
                                tout = tsum / count;
                                return (float) (sum / count);
                            }
                            break;
                        }
                    }
                    // hopeless window (all signal): fall back to the row median
                    return p50;
                };

                front_base = masked_anchor(0, +1, t1);
                back_base = masked_anchor(m_nticks - 1, -1, t2);
            }
            else {  // RB_MEDIAN
                Waveform::realseq_t front_sig(n_bins);
                Waveform::realseq_t back_sig(n_bins);

                for (int j = 0; j < n_bins; ++j) {
                    front_sig.at(j) = signal.at(j);
                    back_sig.at(j) = signal.at(arr.cols()-j-1);
                }

                front_base = WireCell::Waveform::median(front_sig);
                back_base = WireCell::Waveform::median(back_sig);
            }

	    double m = 0;
	    double b = 0;
	    if (t2 - t1 > 1.0) {
	        m = (back_base - front_base)/(t2-t1);
	        b = back_base - m*t2;
	    }
	    else {
	        // degenerate anchors (both windows widened to the full
	        // waveform): subtract a constant, no tilt.
	        b = 0.5*(front_base + back_base);
	    }

	    for (int j = 0; j < m_nticks; ++j) {
	        double corr = m*j+b;
	        arr(i,j) -= corr;
	    }
        }
}



void OmnibusSigProc::decon_2D_init(int plane)
{
    // data part ...
    //Pad the data if needed.
    //A check will be done internally to see if this is needed
    pad_data(plane);

    // first round of FFT on time
    m_c_data[plane] = dft_fwd_r2c(m_r_data[plane], 1);

    // now apply the ch-by-ch response ...
    if (!m_per_chan_resp.empty()) {
        log->debug("call={} applying ch-by-ch electronics response correction", m_count);
        auto cr = Factory::find_tn<IChannelResponse>(m_per_chan_resp);
        auto cr_bins = cr->channel_response_binning();
        if (cr_bins.binsize() != m_period) {
            log->critical("call={} decon_2D_init: channel response size mismatch", m_count);
            THROW(ValueError() << errmsg{"OmnibusSigProc::decon_2D_init: channel response size mismatch"});
        }

        WireCell::Binning tbins(m_fft_nticks, cr_bins.min(), cr_bins.min() + m_fft_nticks * m_period);

        auto ewave = (*m_elecresponse).waveform_samples(tbins);
        const WireCell::Waveform::compseq_t elec = dft_fwd_r2c(ewave);

        // Stack per-channel responses into one 2D array and run a
        // single batched fwd_r2c along the time axis, instead of
        // ~960 separate 1D r2c FFTs.
        const auto& chans = m_channel_range[plane];
        const size_t nchans = chans.size();
        Array::array_xxf ch_resp_2d = Array::array_xxf::Zero(nchans, m_fft_nticks);
        for (size_t i = 0; i < nchans; ++i) {
            const Waveform::realseq_t& tch_resp = cr->channel_response(chans[i].ident);
            const int n = std::min<int>(tch_resp.size(), m_fft_nticks);
            for (int j = 0; j < n; ++j) {
                ch_resp_2d(i, j) = tch_resp[j];
            }
        }
        Array::array_xxc ch_elec_2d = dft_fwd_r2c(ch_resp_2d, 1);

        for (size_t i = 0; i < nchans; ++i) {
            const int irow = chans[i].wire + m_pad_nwires[plane];
            for (int icol = 0; icol != m_c_data[plane].cols(); icol++) {
                const auto four = ch_elec_2d(i, icol);
                if (std::abs(four) != 0) {
                    m_c_data[plane](irow, icol) *= elec.at(icol) / four;
                }
                else {
                    m_c_data[plane](irow, icol) = 0;
                }
            }
        }
    }

    // second round of FFT on wire
    fwd_inplace(m_dft, m_c_data[plane], 0);

    // response part ...
    Array::array_xxf r_resp = Array::array_xxf::Zero(m_r_data[plane].rows(), m_fft_nticks);
    for (size_t i = 0; i != overall_resp[plane].size(); i++) {
        for (int j = 0; j != m_fft_nticks; j++) {
            r_resp(i, j) = overall_resp[plane].at(i).at(j);
        }
    }

    // do first round FFT on the resposne on time
    Array::array_xxc c_resp = dft_fwd_r2c(r_resp, 1);
    // do second round FFT on the response on wire
    fwd_inplace(m_dft, c_resp, 0);

    // Diagnostic dump (off in production): write the input, response and
    // output 2D spectra to a NPZ.  Saved BEFORE the division so we capture
    // the un-deconvolved input spectrum next to the response and decon.
    Array::array_xxc c_input_dump;
    if (m_dump_2d_spectra) {
        c_input_dump = m_c_data[plane];   // copy before in-place division
    }

    // make ratio to the response and apply wire filter
    m_c_data[plane] = m_c_data[plane] / c_resp;

    if (m_dump_2d_spectra) {
        const char* pn = (plane == 0) ? "U" : ((plane == 1) ? "V" : "W");
        std::string fname = m_dump_2d_prefix + "_anode"
                          + std::to_string(m_anode->ident()) + "_plane"
                          + pn + ".npz";
        Array::array_xxc c_resp_dump = c_resp;
        Array::array_xxc c_decon_dump = m_c_data[plane];
        WireCell::Numpy::save2d(c_input_dump, "input",    fname, "w");
        WireCell::Numpy::save2d(c_resp_dump,  "response", fname, "a");
        WireCell::Numpy::save2d(c_decon_dump, "decon",    fname, "a");
        log->info("call={} dumped 2D spectra to {} (shape {}x{})",
                  m_count, fname, c_input_dump.rows(), c_input_dump.cols());
    }

    // Special debug-mode tap: capture the deconvolved spectrum before any
    // software filter (Wire / Wiener / LF) and before any ROI mask.
    // c_rawdecon stays empty in production runs (m_rawdecon_tag == "").
    Array::array_xxc c_rawdecon;
    if (!m_rawdecon_tag.empty()) {
        c_rawdecon = m_c_data[plane];
    }

    // apply software filter on wire
    // const std::vector<std::string> filter_names{"Wire_ind", "Wire_ind", "Wire_col"};
    Waveform::realseq_t wire_filter_wf;
    auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", m_Wire_filters[plane]);
    wire_filter_wf = ncr1->filter_waveform(m_c_data[plane].rows());

    //Save for debugging if requested
    if (m_dump_2d_spectra) {
          const char* pn = (plane == 0) ? "U" : ((plane == 1) ? "V" : "W");
          std::string fname = m_dump_2d_prefix + "_anode"
                            + std::to_string(m_anode->ident()) + "_plane" + pn + ".npz";
          cnpy::npz_save(fname, "wire_filter", wire_filter_wf, "a");
      }

    //Apply filter
    for (int irow = 0; irow < m_c_data[plane].rows(); ++irow) {
        for (int icol = 0; icol < m_c_data[plane].cols(); ++icol) {
            float val = abs(m_c_data[plane](irow, icol));
            if (std::isnan(val)) {
                m_c_data[plane](irow, icol) = -0.0;
            }
            if (std::isinf(val)) {
                m_c_data[plane](irow, icol) = 0.0;
            }
            m_c_data[plane](irow, icol) *= wire_filter_wf.at(irow);
        }
    }

    // do the first round of inverse FFT on wire
    inv_inplace(m_dft, m_c_data[plane], 0);

    // do the second round of inverse FFT on time
    m_r_data[plane] = dft_inv_c2r(m_c_data[plane], 1);

    // do the shift in wire
    const int nrows = m_r_data[plane].rows();
    const int ncols = m_r_data[plane].cols();
    {
        Array::array_xxf arr1(m_wire_shift[plane], ncols);
        arr1 = m_r_data[plane].block(nrows - m_wire_shift[plane], 0, m_wire_shift[plane], ncols);
        Array::array_xxf arr2(nrows - m_wire_shift[plane], ncols);
        arr2 = m_r_data[plane].block(0, 0, nrows - m_wire_shift[plane], ncols);
        m_r_data[plane].block(0, 0, m_wire_shift[plane], ncols) = arr1;
        m_r_data[plane].block(m_wire_shift[plane], 0, nrows - m_wire_shift[plane], ncols) = arr2;
    }

    // do the shift in time
    int time_shift = (m_coarse_time_offset + m_intrinsic_time_offset) / m_period;
    if (time_shift > 0) {
        Array::array_xxf arr1(nrows, ncols - time_shift);
        arr1 = m_r_data[plane].block(0, 0, nrows, ncols - time_shift);
        Array::array_xxf arr2(nrows, time_shift);
        arr2 = m_r_data[plane].block(0, ncols - time_shift, nrows, time_shift);
        m_r_data[plane].block(0, 0, nrows, time_shift) = arr2;
        m_r_data[plane].block(0, time_shift, nrows, ncols - time_shift) = arr1;
    }

    //Unpad the data if needed.
    //A check will be done internally to see if this is needed
    unpad_data(plane);

    // Finalize rawdecon: replay the IFFT + wire-shift + time-shift + unpad
    // path on the pre-Wire-filter spectrum we saved above.  The geometry
    // matches the production wiener/gauss frames so they share a (wire, tick)
    // grid for like-for-like comparison.
    if (!m_rawdecon_tag.empty()) {
        inv_inplace(m_dft, c_rawdecon, 0);                              // inv-FFT in wire
        m_rawdecon_r_data[plane] = dft_inv_c2r(c_rawdecon, 1);        // inv-FFT in time

        const int rd_nrows = m_rawdecon_r_data[plane].rows();
        const int rd_ncols = m_rawdecon_r_data[plane].cols();
        if (m_wire_shift[plane] > 0) {
            Array::array_xxf arr1(m_wire_shift[plane], rd_ncols);
            arr1 = m_rawdecon_r_data[plane].block(rd_nrows - m_wire_shift[plane], 0,
                                                  m_wire_shift[plane], rd_ncols);
            Array::array_xxf arr2(rd_nrows - m_wire_shift[plane], rd_ncols);
            arr2 = m_rawdecon_r_data[plane].block(0, 0,
                                                  rd_nrows - m_wire_shift[plane], rd_ncols);
            m_rawdecon_r_data[plane].block(0, 0,
                                           m_wire_shift[plane], rd_ncols) = arr1;
            m_rawdecon_r_data[plane].block(m_wire_shift[plane], 0,
                                           rd_nrows - m_wire_shift[plane], rd_ncols) = arr2;
        }
        int rd_time_shift = (m_coarse_time_offset + m_intrinsic_time_offset) / m_period;
        if (rd_time_shift > 0) {
            Array::array_xxf arr1(rd_nrows, rd_ncols - rd_time_shift);
            arr1 = m_rawdecon_r_data[plane].block(0, 0, rd_nrows, rd_ncols - rd_time_shift);
            Array::array_xxf arr2(rd_nrows, rd_time_shift);
            arr2 = m_rawdecon_r_data[plane].block(0, rd_ncols - rd_time_shift,
                                                  rd_nrows, rd_time_shift);
            m_rawdecon_r_data[plane].block(0, 0, rd_nrows, rd_time_shift) = arr2;
            m_rawdecon_r_data[plane].block(0, rd_time_shift,
                                           rd_nrows, rd_ncols - rd_time_shift) = arr1;
        }
        // unpad_data() always operates on m_r_data[plane]; swap-in / swap-out
        // so we reuse it without duplicating its body.
        m_r_data[plane].swap(m_rawdecon_r_data[plane]);
        unpad_data(plane);
        m_r_data[plane].swap(m_rawdecon_r_data[plane]);
        // Strip the FFT row-padding and trim time axis to m_nticks so
        // save_data() reads the same (m_nwires × m_nticks) grid that production
        // wiener/gauss live on.  Mirrors the .block() slice at the end of
        // decon_2D_hits / decon_2D_tightROI: derive the row offset from the
        // actual row count (0 once unpad_data() removed the padding, else
        // m_pad_nwires) so it stays in-bounds -- see issue #491.
        const int rd_row_pad = (m_rawdecon_r_data[plane].rows() - m_nwires[plane]) / 2;
        m_rawdecon_r_data[plane] = m_rawdecon_r_data[plane].block(
            rd_row_pad, 0, m_nwires[plane], m_nticks).eval();
    }

    m_c_data[plane] = dft_fwd_r2c(m_r_data[plane], 1);

}

void OmnibusSigProc::pad_data(int plane) {

  //If empty, skip padding
  if (!m_nwires_separate_planes.size()) return;
  //Get the number of separate planes we need to pad between
  auto nwires_separate_planes = m_nwires_separate_planes[plane];
  int npad_blocks = nwires_separate_planes.size();
  if (npad_blocks < 2) return; //Not necessary for < 2

  //Copy the data
  auto temp_data = m_r_data[plane];

  // Real wires start at row m_pad_nwires (see load_data()).
  int row0 = m_pad_nwires[plane];
  int base_rows = m_nwires[plane];
  int base_cols = m_r_data[plane].cols();

  //Get the average baseline for all of these wires
  float baseline = 0.;
  for (int i = 0; i < base_rows; ++i) {
    Waveform::realseq_t signal(base_cols);
    for (int j = 0; j < base_cols; j++) {
      signal.at(j) = m_r_data[plane](row0 + i, j);
    }
    float median = WireCell::Waveform::median(signal);
    baseline += median;
    //std::cout << "row " << i << " median: " << median << std::endl;
  }
  baseline /= base_rows;
  //std::cout << "Avg baseline: " << baseline << std::endl;

  //Pad between every separate plane + one at the beginning.
  //That's the same number as the number of separate planes.
  int total_pad_wires = base_rows + npad_blocks*m_avg_response_nwires;
  m_r_data[plane].resize(total_pad_wires, base_cols);

  int source_index = row0;
  int target_index = m_avg_response_nwires;
  for (int i = 0; i < npad_blocks; ++i) {
    //Fill with baseline
    m_r_data[plane].block(
        target_index - m_avg_response_nwires,
        0,
        m_avg_response_nwires,
        base_cols) = baseline;
    //Fill with data from wires
    int nwires = nwires_separate_planes[i];
    m_r_data[plane].block(target_index, 0, nwires, base_cols)
        = temp_data.block(source_index, 0, nwires, base_cols);
    source_index += nwires;
    target_index += (m_avg_response_nwires + nwires);


  }
}

void OmnibusSigProc::unpad_data(int plane) {
    //If empty, skip unpadding
    if (!m_nwires_separate_planes.size()) return;
    //Get the nwires for the separate, concatenated planes
    std::vector<int> nwires_separate_planes = m_nwires_separate_planes[plane];
    //Check that we actually need to unpad
    if (nwires_separate_planes.size() < 2) return;

    //Get the full, padded_data
    auto padded_data = m_r_data[plane];

    //Nominal size
    int base_rows = m_nwires[plane];
    int base_cols = m_r_data[plane].cols();

    //Put back to normal size
    m_r_data[plane].resize(base_rows, base_cols);

    //For every concatenated set of wires (physically separate planes),
    //Removing the padding
    int npad = m_avg_response_nwires;
    int unpad_start = 0;
    int pad_start = npad;
    for (size_t ipad = 0; ipad < nwires_separate_planes.size(); ++ipad) {
      int nw = nwires_separate_planes[ipad];

      m_r_data[plane].block(unpad_start, 0, nw, base_cols)
        = padded_data.block(pad_start, 0, nw, base_cols);

      unpad_start += nw;
      pad_start += nw + npad;
    }
}

void OmnibusSigProc::decon_2D_ROI_refine(int plane)
{
    // apply software filter on time

    // const std::vector<std::string> filter_names{"Wiener_tight_U", "Wiener_tight_V", "Wiener_tight_W"};
    Waveform::realseq_t roi_hf_filter_wf;

    auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", m_Wiener_tight_filters[plane]);
    roi_hf_filter_wf = ncr1->filter_waveform(m_c_data[plane].cols());

    Array::array_xxc c_data_afterfilter(m_c_data[plane].rows(), m_c_data[plane].cols());
    for (int irow = 0; irow < m_c_data[plane].rows(); ++irow) {
        for (int icol = 0; icol < m_c_data[plane].cols(); ++icol) {
            c_data_afterfilter(irow, icol) = m_c_data[plane](irow, icol) * roi_hf_filter_wf.at(icol);
        }
    }

    // do the second round of inverse FFT on wire
    Array::array_xxf tm_r_data = dft_inv_c2r(c_data_afterfilter, 1);

    // Derive the wire-axis padding offset from the actual row count.  When
    // decon_2D_init()->unpad_data() has already removed the padding (ICARUS
    // "twofaced" separate-planes layout, m_nwires rows) this is 0; otherwise it
    // is m_pad_nwires.  A hard-coded m_pad_nwires overran the array and read
    // adjacent/NaN memory that later crashed restore_baseline (issue #491).
    const int roi_row_pad = (tm_r_data.rows() - m_nwires[plane]) / 2;
    m_r_data[plane] = tm_r_data.block(roi_row_pad, 0, m_nwires[plane], m_nticks);
    restore_baseline(m_r_data[plane]);
}

void OmnibusSigProc::decon_2D_tightROI(int plane)
{
    // apply software filter on time

    Waveform::realseq_t roi_hf_filter_wf;
    if (plane == 0) {
        // auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", "Wiener_tight_U");
        auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", m_Wiener_tight_filters[plane]);
        roi_hf_filter_wf = ncr1->filter_waveform(m_c_data[plane].cols());
        auto ncr2 = Factory::find<IFilterWaveform>("LfFilter", m_ROI_tight_lf_filter);
        auto temp_filter = ncr2->filter_waveform(m_c_data[plane].cols());
        for (size_t i = 0; i != roi_hf_filter_wf.size(); i++) {
            roi_hf_filter_wf.at(i) *= temp_filter.at(i);
        }
    }
    else if (plane == 1) {
        // auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", "Wiener_tight_V");
        auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", m_Wiener_tight_filters[plane]);
        roi_hf_filter_wf = ncr1->filter_waveform(m_c_data[plane].cols());
        auto ncr2 = Factory::find<IFilterWaveform>("LfFilter", m_ROI_tight_lf_filter);
        auto temp_filter = ncr2->filter_waveform(m_c_data[plane].cols());
        for (size_t i = 0; i != roi_hf_filter_wf.size(); i++) {
            roi_hf_filter_wf.at(i) *= temp_filter.at(i);
        }
    }
    else {
        // auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", "Wiener_tight_W");
        auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", m_Wiener_tight_filters[plane]);
        roi_hf_filter_wf = ncr1->filter_waveform(m_c_data[plane].cols());
    }

    Array::array_xxc c_data_afterfilter(m_c_data[plane].rows(), m_c_data[plane].cols());
    for (int irow = 0; irow < m_c_data[plane].rows(); ++irow) {
        for (int icol = 0; icol < m_c_data[plane].cols(); ++icol) {
            c_data_afterfilter(irow, icol) = m_c_data[plane](irow, icol) * roi_hf_filter_wf.at(icol);
        }
    }

    // do the second round of inverse FFT on wire
    Array::array_xxf tm_r_data = dft_inv_c2r(c_data_afterfilter, 1);

    // Derive the wire-axis padding offset from the actual row count.  When
    // decon_2D_init()->unpad_data() has already removed the padding (ICARUS
    // "twofaced" separate-planes layout, m_nwires rows) this is 0; otherwise it
    // is m_pad_nwires.  A hard-coded m_pad_nwires overran the array and read
    // adjacent/NaN memory that later crashed restore_baseline (issue #491).
    const int roi_row_pad = (tm_r_data.rows() - m_nwires[plane]) / 2;
    m_r_data[plane] = tm_r_data.block(roi_row_pad, 0, m_nwires[plane], m_nticks);
    restore_baseline(m_r_data[plane]);
}

// same as above but with "tight" -> "tighter" for ROI filterss.
void OmnibusSigProc::decon_2D_tighterROI(int plane)
{
    // apply software filter on time

    Waveform::realseq_t roi_hf_filter_wf;
    if (plane == 0) {
        // auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", "Wiener_tight_U");
        auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", m_Wiener_tight_filters[plane]);
        roi_hf_filter_wf = ncr1->filter_waveform(m_c_data[plane].cols());
        auto ncr2 = Factory::find<IFilterWaveform>("LfFilter", m_ROI_tighter_lf_filter);
        auto temp_filter = ncr2->filter_waveform(m_c_data[plane].cols());
        for (size_t i = 0; i != roi_hf_filter_wf.size(); i++) {
            roi_hf_filter_wf.at(i) *= temp_filter.at(i);
        }
    }
    else if (plane == 1) {
        // auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", "Wiener_tight_V");
        auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", m_Wiener_tight_filters[plane]);
        roi_hf_filter_wf = ncr1->filter_waveform(m_c_data[plane].cols());
        auto ncr2 = Factory::find<IFilterWaveform>("LfFilter", m_ROI_tighter_lf_filter);
        auto temp_filter = ncr2->filter_waveform(m_c_data[plane].cols());
        for (size_t i = 0; i != roi_hf_filter_wf.size(); i++) {
            roi_hf_filter_wf.at(i) *= temp_filter.at(i);
        }
    }
    else {
        // auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", "Wiener_tight_W");
        auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", m_Wiener_tight_filters[plane]);
        roi_hf_filter_wf = ncr1->filter_waveform(m_c_data[plane].cols());
    }

    Array::array_xxc c_data_afterfilter(m_c_data[plane].rows(), m_c_data[plane].cols());
    for (int irow = 0; irow < m_c_data[plane].rows(); ++irow) {
        for (int icol = 0; icol < m_c_data[plane].cols(); ++icol) {
            c_data_afterfilter(irow, icol) = m_c_data[plane](irow, icol) * roi_hf_filter_wf.at(icol);
        }
    }

    // do the second round of inverse FFT on wire
    Array::array_xxf tm_r_data = dft_inv_c2r(c_data_afterfilter, 1);

    // Derive the wire-axis padding offset from the actual row count.  When
    // decon_2D_init()->unpad_data() has already removed the padding (ICARUS
    // "twofaced" separate-planes layout, m_nwires rows) this is 0; otherwise it
    // is m_pad_nwires.  A hard-coded m_pad_nwires overran the array and read
    // adjacent/NaN memory that later crashed restore_baseline (issue #491).
    const int roi_row_pad = (tm_r_data.rows() - m_nwires[plane]) / 2;
    m_r_data[plane] = tm_r_data.block(roi_row_pad, 0, m_nwires[plane], m_nticks);
    restore_baseline(m_r_data[plane]);
}

void OmnibusSigProc::decon_2D_looseROI(int plane)
{
    if (plane == 2) {
        return;  // don't filter colleciton
    }

    // apply software filter on time

    Waveform::realseq_t roi_hf_filter_wf;
    Waveform::realseq_t roi_hf_filter_wf1;
    Waveform::realseq_t roi_hf_filter_wf2;
    if (plane == 0) {
        // auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", "Wiener_tight_U");
        auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", m_Wiener_tight_filters[plane]);
        roi_hf_filter_wf = ncr1->filter_waveform(m_c_data[plane].cols());
        roi_hf_filter_wf1 = roi_hf_filter_wf;
        {
            auto ncr2 = Factory::find<IFilterWaveform>("LfFilter", m_ROI_loose_lf_filter);
            auto temp_filter = ncr2->filter_waveform(m_c_data[plane].cols());
            for (size_t i = 0; i != roi_hf_filter_wf.size(); i++) {
                roi_hf_filter_wf.at(i) *= temp_filter.at(i);
            }
        }
        {
            auto ncr2 = Factory::find<IFilterWaveform>("LfFilter", m_ROI_tight_lf_filter);
            auto temp_filter = ncr2->filter_waveform(m_c_data[plane].cols());
            for (size_t i = 0; i != roi_hf_filter_wf.size(); i++) {
                roi_hf_filter_wf1.at(i) *= temp_filter.at(i);
            }
        }
    }
    else if (plane == 1) {
        // auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", "Wiener_tight_V");
        auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", m_Wiener_tight_filters[plane]);
        roi_hf_filter_wf = ncr1->filter_waveform(m_c_data[plane].cols());
        roi_hf_filter_wf1 = roi_hf_filter_wf;
        {
            auto ncr2 = Factory::find<IFilterWaveform>("LfFilter", m_ROI_loose_lf_filter);
            auto temp_filter = ncr2->filter_waveform(m_c_data[plane].cols());
            for (size_t i = 0; i != roi_hf_filter_wf.size(); i++) {
                roi_hf_filter_wf.at(i) *= temp_filter.at(i);
            }
        }
        {
            auto ncr2 = Factory::find<IFilterWaveform>("LfFilter", m_ROI_tight_lf_filter);
            auto temp_filter = ncr2->filter_waveform(m_c_data[plane].cols());
            for (size_t i = 0; i != roi_hf_filter_wf.size(); i++) {
                roi_hf_filter_wf1.at(i) *= temp_filter.at(i);
            }
        }
    }
    else {
        // auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", "Wiener_tight_W");
        auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", m_Wiener_tight_filters[plane]);
        roi_hf_filter_wf = ncr1->filter_waveform(m_c_data[plane].cols());
    }

    const int n_lfn_nn = 2;
    const int n_bad_nn = plane ? 1 : 2;

    // Fill all rows with the default filter first, matching the pattern in
    // decon_2D_tightROI / decon_2D_ROI_refine / decon_2D_charge.  Without
    // this initial pass, rows of c_data_afterfilter beyond och.wire (the
    // FFT-padding rows m_nwires..m_fft_nwires-1) remain UNINITIALIZED;
    // their inv_c2r output is then garbage and gets selected by the
    // m_pad_nwires-offset .block() extract into the LAST m_pad_nwires rows of
    // m_r_data (OSP wires m_nwires-m_pad_nwires..m_nwires-1), corrupting
    // those wires' values non-deterministically across runs (ASLR-dependent
    // heap garbage).  Per-channel filter overrides for bad / lf_noisy
    // neighbors are applied as a second pass below.
    Array::array_xxc c_data_afterfilter(m_c_data[plane].rows(), m_c_data[plane].cols());
    for (int irow = 0; irow < m_c_data[plane].rows(); ++irow) {
        for (int icol = 0; icol < m_c_data[plane].cols(); ++icol) {
            c_data_afterfilter(irow, icol) = m_c_data[plane](irow, icol) * roi_hf_filter_wf.at(icol);
        }
    }
    for (auto och : m_channel_range[plane]) {
        if (masked_neighbors("bad", och, n_bad_nn) or masked_neighbors("lf_noisy", och, n_lfn_nn)) {
            const int irow = och.wire;
            for (int icol = 0; icol < m_c_data[plane].cols(); ++icol) {
                c_data_afterfilter(irow, icol) = m_c_data[plane](irow, icol) * roi_hf_filter_wf1.at(icol);
            }
        }
    }

    // do the second round of inverse FFT on wire
    Array::array_xxf tm_r_data = dft_inv_c2r(c_data_afterfilter, 1);

    // Derive the wire-axis padding offset from the actual row count.  When
    // decon_2D_init()->unpad_data() has already removed the padding (ICARUS
    // "twofaced" separate-planes layout, m_nwires rows) this is 0; otherwise it
    // is m_pad_nwires.  A hard-coded m_pad_nwires overran the array and read
    // adjacent/NaN memory that later crashed restore_baseline (issue #491).
    const int roi_row_pad = (tm_r_data.rows() - m_nwires[plane]) / 2;
    m_r_data[plane] = tm_r_data.block(roi_row_pad, 0, m_nwires[plane], m_nticks);
    restore_baseline(m_r_data[plane]);
}

// similar as decon_2D_looseROI() but without tightLF
void OmnibusSigProc::decon_2D_looseROI_debug_mode(int plane)
{
    // apply software filter on time
    if (plane == 2) {
        return;  // don't filter colleciton
    }

    Waveform::realseq_t roi_hf_filter_wf;
    if (plane == 0) {
        // auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", "Wiener_tight_U");
        auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", m_Wiener_tight_filters[plane]);
        roi_hf_filter_wf = ncr1->filter_waveform(m_c_data[plane].cols());
        auto ncr2 = Factory::find<IFilterWaveform>("LfFilter", m_ROI_loose_lf_filter);
        auto temp_filter = ncr2->filter_waveform(m_c_data[plane].cols());
        for (size_t i = 0; i != roi_hf_filter_wf.size(); i++) {
            roi_hf_filter_wf.at(i) *= temp_filter.at(i);
        }
    }
    else if (plane == 1) {
        // auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", "Wiener_tight_V");
        auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", m_Wiener_tight_filters[plane]);
        roi_hf_filter_wf = ncr1->filter_waveform(m_c_data[plane].cols());
        auto ncr2 = Factory::find<IFilterWaveform>("LfFilter", m_ROI_loose_lf_filter);
        auto temp_filter = ncr2->filter_waveform(m_c_data[plane].cols());
        for (size_t i = 0; i != roi_hf_filter_wf.size(); i++) {
            roi_hf_filter_wf.at(i) *= temp_filter.at(i);
        }
    }
    else {
        // auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", "Wiener_tight_W");
        auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", m_Wiener_tight_filters[plane]);
        roi_hf_filter_wf = ncr1->filter_waveform(m_c_data[plane].cols());
    }

    Array::array_xxc c_data_afterfilter(m_c_data[plane].rows(), m_c_data[plane].cols());
    for (int irow = 0; irow < m_c_data[plane].rows(); ++irow) {
        for (int icol = 0; icol < m_c_data[plane].cols(); ++icol) {
            c_data_afterfilter(irow, icol) = m_c_data[plane](irow, icol) * roi_hf_filter_wf.at(icol);
        }
    }

    // do the second round of inverse FFT on wire
    Array::array_xxf tm_r_data = dft_inv_c2r(c_data_afterfilter, 1);

    // Derive the wire-axis padding offset from the actual row count.  When
    // decon_2D_init()->unpad_data() has already removed the padding (ICARUS
    // "twofaced" separate-planes layout, m_nwires rows) this is 0; otherwise it
    // is m_pad_nwires.  A hard-coded m_pad_nwires overran the array and read
    // adjacent/NaN memory that later crashed restore_baseline (issue #491).
    const int roi_row_pad = (tm_r_data.rows() - m_nwires[plane]) / 2;
    m_r_data[plane] = tm_r_data.block(roi_row_pad, 0, m_nwires[plane], m_nticks);
    restore_baseline(m_r_data[plane]);
}

// return true if any channels w/in +/- nnn, inclusive, of the channel has the mask.
bool OmnibusSigProc::masked_neighbors(const std::string& cmname, OspChan& ochan, int nnn)
{
    // take care of boundary cases
    int lo_wire = ochan.wire - nnn;
    int lo_chan = ochan.channel - nnn;
    while (lo_wire < 0) {
        ++lo_wire;
        ++lo_chan;
    }
    const int nwires = m_nwires[ochan.plane];
    int hi_wire = ochan.wire + nnn;
    int hi_chan = ochan.channel + nnn;
    while (hi_wire >= nwires) {
        --hi_wire;
        --hi_chan;
    }
    if (hi_chan < lo_chan) {  // how?  bogus inputs?
        return false;
    }

    auto& cm = m_wanmm[cmname];
    for (int och = lo_chan; och <= hi_chan; ++och) {
        if (cm.find(och) != cm.end()) {
            return true;
        }
    }
    return false;
}

void OmnibusSigProc::decon_2D_hits(int plane)
{
    // apply software filter on time

    Waveform::realseq_t roi_hf_filter_wf;
    if (plane == 0) {
        // auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", "Wiener_wide_U");
        auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", m_Wiener_wide_filters[plane]);
        roi_hf_filter_wf = ncr1->filter_waveform(m_c_data[plane].cols());
    }
    else if (plane == 1) {
        // auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", "Wiener_wide_V");
        auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", m_Wiener_wide_filters[plane]);
        roi_hf_filter_wf = ncr1->filter_waveform(m_c_data[plane].cols());
    }
    else {
        // auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", "Wiener_wide_W");
        auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", m_Wiener_wide_filters[plane]);
        roi_hf_filter_wf = ncr1->filter_waveform(m_c_data[plane].cols());
    }

    Array::array_xxc c_data_afterfilter(m_c_data[plane].rows(), m_c_data[plane].cols());
    for (int irow = 0; irow < m_c_data[plane].rows(); ++irow) {
        for (int icol = 0; icol < m_c_data[plane].cols(); ++icol) {
            c_data_afterfilter(irow, icol) = m_c_data[plane](irow, icol) * roi_hf_filter_wf.at(icol);
        }
    }

    // do the second round of inverse FFT on wire
    Array::array_xxf tm_r_data = dft_inv_c2r(c_data_afterfilter, 1);
    // Derive the wire-axis padding offset from the actual row count.  When
    // decon_2D_init()->unpad_data() has already removed the padding (ICARUS
    // "twofaced" separate-planes layout, m_nwires rows) this is 0; otherwise it
    // is m_pad_nwires.  A hard-coded m_pad_nwires overran the array and read
    // adjacent/NaN memory that later crashed restore_baseline (issue #491).
    const int roi_row_pad = (tm_r_data.rows() - m_nwires[plane]) / 2;
    m_r_data[plane] = tm_r_data.block(roi_row_pad, 0, m_nwires[plane], m_nticks);
    if (plane == 2) {
        restore_baseline(m_r_data[plane]);
    }
}

void OmnibusSigProc::decon_2D_charge(int plane)
{
    // apply software filter on time

    Waveform::realseq_t roi_hf_filter_wf;
    if (plane == 0) {
        auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", m_Gaus_wide_filter);
        roi_hf_filter_wf = ncr1->filter_waveform(m_c_data[plane].cols());
    }
    else if (plane == 1) {
        auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", m_Gaus_wide_filter);
        roi_hf_filter_wf = ncr1->filter_waveform(m_c_data[plane].cols());
    }
    else {
        auto ncr1 = Factory::find<IFilterWaveform>("HfFilter", m_Gaus_wide_filter);
        roi_hf_filter_wf = ncr1->filter_waveform(m_c_data[plane].cols());
    }

    Array::array_xxc c_data_afterfilter(m_c_data[plane].rows(), m_c_data[plane].cols());
    for (int irow = 0; irow < m_c_data[plane].rows(); ++irow) {
        for (int icol = 0; icol < m_c_data[plane].cols(); ++icol) {
            c_data_afterfilter(irow, icol) = m_c_data[plane](irow, icol) * roi_hf_filter_wf.at(icol);
        }
    }

    // do the second round of inverse FFT on wire
    Array::array_xxf tm_r_data = dft_inv_c2r(c_data_afterfilter, 1);
    // Derive the wire-axis padding offset from the actual row count.  When
    // decon_2D_init()->unpad_data() has already removed the padding (ICARUS
    // "twofaced" separate-planes layout, m_nwires rows) this is 0; otherwise it
    // is m_pad_nwires.  A hard-coded m_pad_nwires overran the array and read
    // adjacent/NaN memory that later crashed restore_baseline (issue #491).
    const int roi_row_pad = (tm_r_data.rows() - m_nwires[plane]) / 2;
    m_r_data[plane] = tm_r_data.block(roi_row_pad, 0, m_nwires[plane], m_nticks);
    if (plane == 2) {
        restore_baseline(m_r_data[plane]);
    }
}

bool OmnibusSigProc::operator()(const input_pointer& in, output_pointer& out)
{
    out = nullptr;
    if (!in) {
        log->debug("EOS at call={} anode={}",
                   m_count, m_anode->ident());
        ++m_count;
        return true;
    }
    log->debug("call={} input frame: {}", m_count, Aux::taginfo(in));

    const size_t ntraces = in->traces()->size();
    if (!ntraces) {
        out = std::make_shared<Aux::SimpleFrame>(in->ident(), in->time(), std::make_shared<ITrace::vector>(), in->tick());
        log->debug("call={} forwarding empty frame={} ",
                   m_count, out->ident());
        ++m_count;
        return true;
    }

    // Convert to OSP cmm indexed by OSB sequential channels, NOT WCT channel ID.
    m_wanmm.clear();
    // double emap: name -> channel -> pair<int,int>
    for (auto cm : in->masks()) {
        const std::string name = cm.first;
        for (auto m : cm.second) {
            const int wct_channel_ident = m.first;
            const OspChan& och = m_channel_map[wct_channel_ident];
            if (och.plane < 0) {
                continue;  // in case user gives us multi apa frame
            }
            // need to make sure the input names follow the OSP convention
            // e.g., bad, ls_noisy
            m_wanmm[name][och.channel] = m.second;
        }
    }

    ITrace::vector* itraces = new ITrace::vector;  // will become shared_ptr.
    IFrame::trace_summary_t thresholds;
    IFrame::trace_list_t wiener_traces, gauss_traces;
    // here are some trace lists for debug mode
    IFrame::trace_list_t tight_lf_traces, loose_lf_traces, cleanup_roi_traces, break_roi_loop1_traces,
        break_roi_loop2_traces, shrink_roi_traces, extend_roi_traces;
    IFrame::trace_list_t mp2_roi_traces, mp3_roi_traces;
    IFrame::trace_list_t decon_charge_traces;
    IFrame::trace_list_t rawdecon_traces;   // pre-filter pre-ROI tap (special mode)

    // initialize the overall response function ...
    init_overall_response(in);

    // create a class for ROIs ...
    ROI_formation roi_form(m_wanmm, m_nwires[0], m_nwires[1], m_nwires[2], m_nticks, m_th_factor_ind, m_th_factor_col,
                           m_pad, m_asy, m_rebin, m_l_factor, m_l_max_th, m_l_factor1, m_l_short_length,
                           m_l_jump_one_bin);
    roi_form.set_mad_rms(m_roi_mad_rms);
    ROI_refinement roi_refine(
        m_wanmm, m_nwires[0], m_nwires[1], m_nwires[2], m_r_th_factor, m_r_fake_signal_low_th, m_r_fake_signal_high_th,
        m_r_fake_signal_low_th_ind_factor, m_r_fake_signal_high_th_ind_factor, m_r_pad, m_r_break_roi_loop, m_r_th_peak,
        m_r_sep_peak, m_r_low_peak_sep_threshold_pre, m_r_max_npeaks, m_r_sigma, m_r_th_percent, m_isWrapped);  //
    // Apply optional per-plane refinement overrides (empty => no-op => scalar
    // knobs used for every plane, bit-identical legacy behaviour).
    if (!m_r_th_factor_planes.empty()) roi_refine.set_th_factor_planes(m_r_th_factor_planes);
    if (!m_r_pad_planes.empty()) roi_refine.set_pad_planes(m_r_pad_planes);
    roi_refine.set_erase_stale_contained(m_r_erase_stale_contained);

    const std::vector<float>* perplane_thresholds[3] = {&roi_form.get_uplane_rms(), &roi_form.get_vplane_rms(),
                                                        &roi_form.get_wplane_rms()};

    for (int iplane = 0; iplane != 3; ++iplane) {
        auto it = std::find(m_process_planes.begin(), m_process_planes.end(), iplane);
        if (it == m_process_planes.end()) continue;
        const std::vector<float>& perwire_rmses = *perplane_thresholds[iplane];

        // load data into EIGEN matrices ...
        load_data(in, iplane);  // load into a large matrix
        // initial decon ...
                
        // additional filters for overall resposne
        if (!m_filter_resps_tn.empty()) {
            for (size_t i = 0; i != overall_resp[iplane].size(); i++) {
                auto fltresp = Factory::find_tn<IChannelResponse>(m_filter_resps_tn[iplane]);
                const Waveform::realseq_t& flt = fltresp->channel_response(i); // filter at wire: i
                for (int j = 0; j != std::min<int>(m_fft_nticks, flt.size()); j++) {
                    overall_resp[iplane].at(i).at(j) *= flt.at(j); 
                }
            }
        }

        decon_2D_init(iplane);  // decon in large matrix
        check_data(iplane, "after 2D init");

        // Special-mode tap: save the bare pre-Wire-filter, pre-ROI deconvolved
        // waveform that decon_2D_init() stashed into m_rawdecon_r_data.  Done
        // BEFORE decon_2D_*ROI overwrites the intermediate buffers.
        if (!m_rawdecon_tag.empty()) {
            IFrame::trace_list_t perframe;
            std::vector<double> dummy_thr;
            // save_data() reads from m_r_data[iplane]; swap so it picks up
            // the rawdecon buffer, then swap back to keep the rest of the
            // loop unaffected.
            m_r_data[iplane].swap(m_rawdecon_r_data[iplane]);
            save_data(*itraces, perframe, iplane, perwire_rmses, dummy_thr,
                      m_rawdecon_tag, /*save_negative_charge=*/true);
            m_r_data[iplane].swap(m_rawdecon_r_data[iplane]);
            rawdecon_traces.insert(rawdecon_traces.end(),
                                   perframe.begin(), perframe.end());
        }

        // Form tight ROIs
        if (iplane != 2) {  // induction wire planes
            if (m_use_roi_refinement) {
                decon_2D_tighterROI(iplane);
                Array::array_xxf r_data_tight = m_r_data[iplane];
                //      r_data_tight = m_r_data[plane];
                decon_2D_tightROI(iplane);
                roi_form.find_ROI_by_decon_itself(iplane, m_r_data[iplane], r_data_tight);
            }
        }
        else {  // collection wire planes
            decon_2D_tightROI(iplane);
            roi_form.find_ROI_by_decon_itself(iplane, m_r_data[iplane]);
        }
        check_data(iplane, "after 2D tight ROI");

        // save_data passes perwire_rmses to dummy, which will not be used
        std::vector<double> dummy;
        // [wgu] save decon result after tight LF
        if (m_use_roi_debug_mode and !m_tight_lf_tag.empty()) {
            save_data(*itraces, tight_lf_traces, iplane, perwire_rmses, dummy, "tight_lf", true);
        }

        // Form loose ROIs
        if (iplane != 2) {
            // [wgu] save decon result after loose LF
            if (m_use_roi_debug_mode) {
                decon_2D_looseROI_debug_mode(iplane);
                if (!m_loose_lf_tag.empty()) {
                    save_data(*itraces, loose_lf_traces, iplane, perwire_rmses, dummy, "loose_lf", true);
                }
            }

            if (m_use_roi_refinement) {
                decon_2D_looseROI(iplane);
                roi_form.find_ROI_loose(iplane, m_r_data[iplane]);
                decon_2D_ROI_refine(iplane);
            }
        }

        // [wgu] collection plane does not need loose LF
        // but save something to be consistent
        if (m_use_roi_debug_mode and iplane == 2) {
            if (!m_loose_lf_tag.empty()) {
                save_data(*itraces, loose_lf_traces, iplane, perwire_rmses, dummy, "loose_lf", true);
            }
        }

        check_data(iplane, "after 2D ROI refine");

        // Refine ROIs
        if (m_use_roi_refinement) roi_refine.load_data(iplane, m_r_data[iplane], roi_form);
        else {
            /// TODO: streamline the logics
            // special case to dump decon without needs of ROIs
            if (m_use_roi_debug_mode and !m_decon_charge_tag.empty()) {
                decon_2D_charge(iplane);
                save_data(*itraces, decon_charge_traces, iplane, perwire_rmses, dummy, "decon", true);
            }
            m_c_data[iplane].resize(0, 0);  // clear memory
            m_r_data[iplane].resize(0, 0);  // clear memory
        }
    }

    if (m_use_roi_refinement) {
        for (int iplane = 0; iplane != 3; ++iplane) {
            auto it = std::find(m_process_planes.begin(), m_process_planes.end(), iplane);
            if (it == m_process_planes.end()) continue;

            // roi_refine.refine_data(iplane, roi_form);

            roi_refine.CleanUpROIs(iplane);
            roi_refine.generate_merge_ROIs(iplane);

            if (m_use_roi_debug_mode and !m_cleanup_roi_tag.empty()) {
                save_roi(*itraces, cleanup_roi_traces, iplane, roi_refine.get_rois_by_plane(iplane));
            }

            if (m_use_multi_plane_protection) {
                for (const auto& f : m_anode->faces()) {
                    // mp3: 3 plane protection based on cleaup ROI
                    // f->which(): per-Anode face index
                    // Default values: wire_resolution = 2, nbounds_layers = 2
                    roi_refine.MP3ROI(iplane, m_anode, f, m_roi_ch_ch_ident, roi_form, m_mp_th1, m_mp_th2, m_mp_tick_resolution, 2, 2, m_plane2layer, m_MP_feature_val_method);
                    // mp2: 2 plane protection based on cleaup ROI
                    roi_refine.MP2ROI(iplane, m_anode, f, m_roi_ch_ch_ident, roi_form, m_mp_th1, m_mp_th2, m_mp_tick_resolution, 2, 2, m_plane2layer, m_MP_feature_val_method);
                }
                save_mproi(*itraces, mp3_roi_traces, iplane, roi_refine.get_mp3_rois());
                save_mproi(*itraces, mp2_roi_traces, iplane, roi_refine.get_mp2_rois());
                if (m_do_not_mp_protect_traditional) {
                    // clear mp after saving to itraces
                    roi_refine.get_mp3_rois().clear();
                    roi_refine.get_mp2_rois().clear();
                }
            }
        }

        for (int iplane = 0; iplane != 3; ++iplane) {
            auto it = std::find(m_process_planes.begin(), m_process_planes.end(), iplane);
            if (it == m_process_planes.end()) continue;

            const std::vector<float>& perwire_rmses = *perplane_thresholds[iplane];

            const int break_roi_loop = m_r_break_roi_loop_planes.empty()
                                           ? m_r_break_roi_loop
                                           : m_r_break_roi_loop_planes.at(iplane);
            for (int qx = 0; qx != break_roi_loop; qx++) {
                roi_refine.BreakROIs(iplane, roi_form);
                roi_refine.CheckROIs(iplane, roi_form);
                roi_refine.CleanUpROIs(iplane);
                if (m_use_roi_debug_mode) {
                    if (qx == 0 and !m_break_roi_loop1_tag.empty()) {
                        save_roi(*itraces, break_roi_loop1_traces, iplane, roi_refine.get_rois_by_plane(iplane));
                    }
                    if (qx == 1 and !m_break_roi_loop2_tag.empty()) {
                        save_roi(*itraces, break_roi_loop2_traces, iplane, roi_refine.get_rois_by_plane(iplane));
                    }
                }
            }

            roi_refine.ShrinkROIs(iplane, roi_form);
            check_data(iplane, "after roi refine shrink");
            roi_refine.CheckROIs(iplane, roi_form);
            check_data(iplane, "after roi refine check");
            roi_refine.CleanUpROIs(iplane);
            if (m_use_roi_debug_mode and !m_shrink_roi_tag.empty()) {
                save_roi(*itraces, shrink_roi_traces, iplane, roi_refine.get_rois_by_plane(iplane));
            }

            if (iplane == 2) {
                roi_refine.CleanUpCollectionROIs();
            }
            else {
                roi_refine.CleanUpInductionROIs(iplane);
            }
            check_data(iplane, "after roi refine cleanup");

            roi_refine.ExtendROIs(iplane);
            check_data(iplane, "after roi refine extend");

            if (m_use_roi_debug_mode and !m_extend_roi_tag.empty()) {
                save_ext_roi(*itraces, extend_roi_traces, iplane, roi_refine.get_rois_by_plane(iplane));
            }

            // merge results ...
            decon_2D_hits(iplane);
            check_data(iplane, "after decon 2D hits");
            roi_refine.apply_roi(iplane, m_r_data[iplane]);
            check_data(iplane, "after roi refine apply");
            // roi_form.apply_roi(iplane, m_r_data[plane],1);
            if (!m_wiener_tag.empty()) {
                // We only use an intermediate index list here to give
                // some clarity to log msg about range added
                IFrame::trace_list_t perframe;
                save_data(*itraces, perframe, iplane, perwire_rmses, thresholds, "wiener", m_save_negative_charge);
                wiener_traces.insert(wiener_traces.end(), perframe.begin(), perframe.end());
            }

            if (!m_filter_resps_tn.empty()) {
                // reload data and field response
                init_overall_response(in);
                load_data(in, iplane); 
                decon_2D_init(iplane);  // decon in large matrix
            }

            decon_2D_charge(iplane);
            std::vector<double> dummy_thresholds;
            if (m_use_roi_debug_mode and !m_decon_charge_tag.empty()) {
                save_data(*itraces, decon_charge_traces, iplane, perwire_rmses, dummy_thresholds, "decon", true);
            }
            roi_refine.apply_roi(iplane, m_r_data[iplane]);
            // roi_form.apply_roi(iplane, m_r_data[plane],1);
            if (!m_gauss_tag.empty()) {
                // We only use an intermediate index list here to give
                // some clarity to log msg about range added
                IFrame::trace_list_t perframe;
                save_data(*itraces, perframe, iplane, perwire_rmses, dummy_thresholds, "gauss", m_save_negative_charge);
                gauss_traces.insert(gauss_traces.end(), perframe.begin(), perframe.end());
            }

            m_c_data[iplane].resize(0, 0);  // clear memory
            m_r_data[iplane].resize(0, 0);  // clear memory
            m_rawdecon_r_data[iplane].resize(0, 0);  // clear memory (no-op if unused)
        } // loop over planes
    } // m_use_roi_refinement

    // clear the overall response
    // for (int i = 0; i != 3; i++) {
    //     overall_resp[i].clear();
    // }

    auto sframe = new Aux::SimpleFrame(in->ident(), in->time(), ITrace::shared_vector(itraces), in->tick(), in->masks());
    sframe->tag_frame(m_frame_tag);

    // this assumes save_data produces itraces in OSP channel order
    // std::vector<float> perplane_thresholds[3] = {
    //   roi_form.get_uplane_rms(),
    //   roi_form.get_vplane_rms(),
    //   roi_form.get_wplane_rms()
    // };

    // IFrame::trace_summary_t threshold;
    // for (int iplane=0; iplane<3; ++iplane) {
    //   for (float val : perplane_thresholds[iplane]) {
    //     threshold.push_back((double)val);
    //   }
    // }

    if (m_use_roi_refinement) {
        if (!m_wiener_tag.empty()) {
            sframe->tag_traces(m_wiener_tag, wiener_traces, thresholds);
        }
        if (!m_gauss_tag.empty()) {
            sframe->tag_traces(m_gauss_tag, gauss_traces);
        }
    }

    if (!m_rawdecon_tag.empty()) {
        sframe->tag_traces(m_rawdecon_tag, rawdecon_traces);
    }

    if (m_use_roi_debug_mode) {
        if (!m_loose_lf_tag.empty()) {
            sframe->tag_traces(m_loose_lf_tag, loose_lf_traces);
        }
        if(!m_decon_charge_tag.empty()) {
            sframe->tag_traces(m_decon_charge_tag, decon_charge_traces);
        }
        if(!m_tight_lf_tag.empty()) {
            sframe->tag_traces(m_tight_lf_tag, tight_lf_traces);
        }
        if (!m_cleanup_roi_tag.empty()) {
            sframe->tag_traces(m_cleanup_roi_tag, cleanup_roi_traces);
        }
        if(!m_break_roi_loop1_tag.empty()) {
            sframe->tag_traces(m_break_roi_loop1_tag, break_roi_loop1_traces);
        }
        if (!m_break_roi_loop2_tag.empty()) {
            sframe->tag_traces(m_break_roi_loop2_tag, break_roi_loop2_traces);
        }
        if (!m_shrink_roi_tag.empty()) {
            sframe->tag_traces(m_shrink_roi_tag, shrink_roi_traces);
        }
        if (!m_extend_roi_tag.empty()) {
            sframe->tag_traces(m_extend_roi_tag, extend_roi_traces);
        }
    }

    if (m_use_multi_plane_protection) {
        sframe->tag_traces(m_mp3_roi_tag, mp3_roi_traces);
        sframe->tag_traces(m_mp2_roi_tag, mp2_roi_traces);
    }

    log->debug("call={} produce {} "
               "traces: {} {}, {} {}, {} {}, frame tag: {}",
               m_count,
               itraces->size(),
               wiener_traces.size(), m_wiener_tag,
               decon_charge_traces.size(), m_decon_charge_tag,
               gauss_traces.size(), m_gauss_tag,
               m_frame_tag);

    out = IFrame::pointer(sframe);

    log->debug("call={} output frame: {}", m_count, Aux::taginfo(out));

    ++m_count;

    return true;
}

// Local Variables:
// mode: c++
// c-basic-offset: 4
// End:
