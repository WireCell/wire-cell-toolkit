/** Mark the parts of each waveform that look like signal.

    This is for measuring noise from data that also holds signal.  The
    filter does not change the waveforms.  It adds, for each channel, the
    ranges of ticks to leave out of a noise measurement, as a channel mask
    map of the frame under a configurable label.

    A sample is taken as signal when it is further from the waveform's median
    than "nsigma" times the spread, for at least "min_ticks" samples in a row.
    The spread is estimated from the median absolute deviation, which a signal
    occupying a minority of the waveform does not move.  Each such excursion
    is widened by "pad" ticks on both sides, to cover the tails of the pulse,
    and overlapping ranges are merged.
*/

#ifndef WIRECELLGEN_SIGNALVETO
#define WIRECELLGEN_SIGNALVETO

#include "WireCellIface/IFrameFilter.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellAux/Logger.h"

#include <string>
#include <utility>
#include <vector>

namespace WireCell::Gen {

    namespace Veto {

        /// Half-open tick ranges [begin, end).
        using Ranges = std::vector<std::pair<int, int>>;

        /// The median of the wave and its spread, as 1.4826 times the median
        /// absolute deviation (equal to sigma for a Gaussian).
        std::pair<double, double> median_spread(const std::vector<float>& wave);

        /// The ranges of the wave that look like signal.
        Ranges find(const std::vector<float>& wave, double nsigma, int pad, int min_ticks);

        /// The complement of sorted, merged ranges within [0, size).
        Ranges clean(const Ranges& vetoed, int size);
    }

    class SignalVeto : public Aux::Logger, public IFrameFilter, public IConfigurable {
       public:
        SignalVeto();
        virtual ~SignalVeto();

        // IFrameFilter
        virtual bool operator()(const input_pointer& in, output_pointer& out);

        // IConfigurable
        virtual void configure(const WireCell::Configuration& config);
        virtual WireCell::Configuration default_configuration() const;

       private:
        /// Configuration:
        ///
        /// tag - the tag of the traces to examine.  Empty (default) takes the
        /// untagged traces.
        std::string m_tag{""};

        /// label - the name of the channel mask map to add (default "veto").
        std::string m_label{"veto"};

        /// nsigma - threshold in units of the waveform's spread (default 4).
        double m_nsigma{4.0};

        /// pad - ticks to add either side of an excursion (default 25).
        int m_pad{25};

        /// min_ticks - consecutive samples over threshold that make an
        /// excursion (default 2).
        int m_min_ticks{2};

        std::size_t m_count{0};
    };

}  // namespace WireCell::Gen

#endif
