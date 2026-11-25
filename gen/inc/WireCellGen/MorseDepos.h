/** Make a "Morse" pattern of point depos aligned to the wires of each plane.

    The pattern measures the point-spread of simulation plus signal
    processing.  For each targeted wire plane it holds a few short tracks.
    Each track runs along the wire direction and so shows as a dot in that
    plane's view.  The tracks of one plane share one time, and each plane has
    its own time, so the activity of one plane does not overlap another's.
    Along the pitch direction, track number i sits

        i * (pitch_jump + impact_jump) pitches

    from the central wire.  Each track is thus over a wire at a different
    impact position, from zero to half a pitch.

    All depos are at the response plane and have no Gaussian extent: they are
    as if already drifted.

    This is a C++ port of wirecell.gen.morse.generate from wire-cell-python.

    The component is an IDepoSetFilter so that it can be driven by a source
    of (possibly empty) depo sets, one pattern per input set.  The depos of
    the input are ignored.  The output set takes the ident of the input.
*/

#ifndef WIRECELLGEN_MORSEDEPOS
#define WIRECELLGEN_MORSEDEPOS

#include "WireCellIface/IDepoSetFilter.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellAux/Logger.h"
#include "WireCellUtil/Point.h"
#include "WireCellUtil/Units.h"

#include <vector>

namespace WireCell::Gen {

    namespace Morse {

        /// What the pattern needs to know of one wire plane.
        struct Plane {
            int index{0};        // 0,1,2: sets the time of the plane's tracks
            Point center;        // center of the central wire, at the response plane
            Vector wire;         // unit vector along the wires
            Vector pitch;        // unit vector along the pitch
            double pitch_mag{0}; // distance between wires
        };

        struct Params {
            double length{1 * units::mm};       // of each track
            double step_size{0.1 * units::mm};  // between depos along a track
            double time_jump{500 * units::us};  // between the times of planes
            double pitch_jump{25};              // pitches between tracks
            double impact_jump{0.1};            // extra fraction of a pitch per track
            double electron_density{250000 / units::mm};  // electrons per length
        };

        /// Number of tracks per plane.
        int ntracks(const Params& par);

        /// Number of depos per track.
        int nsteps(const Params& par);

        /// The depos for the given planes.
        IDepo::vector generate(const std::vector<Plane>& planes, const Params& par);
    }

    class MorseDepos : public Aux::Logger, public IDepoSetFilter, public IConfigurable {
       public:
        MorseDepos();
        virtual ~MorseDepos();

        // IDepoSetFilter
        virtual bool operator()(const input_pointer& in, output_pointer& out);

        // IConfigurable
        virtual void configure(const WireCell::Configuration& config);
        virtual WireCell::Configuration default_configuration() const;

       private:
        /// Configuration:
        ///
        /// anode - type:name of the IAnodePlane giving wire geometry.
        ///
        /// face - the ident of the anode face to target (default 0).
        ///
        /// planes - array of plane indices to target (default [0,1,2]).
        ///
        /// response_x - the absolute X of the response plane.  If not given,
        /// it is the mean X of the wires of the last plane displaced into the
        /// drift volume by "response".
        ///
        /// response - distance from the last plane to the response plane, used
        /// when response_x is not given (default 10 cm).
        ///
        /// length, step_size, time_jump, pitch_jump, impact_jump,
        /// electron_density - see Morse::Params.
        Morse::Params m_params;
        std::vector<Morse::Plane> m_planes;
        IDepo::vector m_depos;
        std::size_t m_count{0};
    };

}  // namespace WireCell::Gen

#endif
