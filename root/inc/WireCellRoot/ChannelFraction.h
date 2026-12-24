/** pr_ml doc 110 / 117 (rec_fraction_sense): the place of a fitted point in channel numbers.
 *
 * The fit gives a point's place on a plane as a wire number with a fraction: floor = the wire, fraction = how far
 * towards the NEXT wire.  The tracking files give it in channel numbers.  Where the channel numbers fall as the wire
 * numbers rise (planes of PDHD, PDVD and FD-HD), the next wire is the channel BELOW: the fraction has to be taken off
 * and not added.  Added, the place is wrong by twice the fraction, 0 to 2 channels.
 */
#ifndef WIRECELLROOT_CHANNELFRACTION_H
#define WIRECELLROOT_CHANNELFRACTION_H

#include <cstddef>
#include <vector>

namespace WireCell::Root {

    /// Do the channel numbers of a plane rise (+1) or fall (-1) with the wire numbers?  `chan` = channel number by wire.  The sign that
    /// most neighbours have: a strip that comes back on the face (wrapped wires) makes single jumps the other way.  A tie, a plane of
    /// one wire, or an unknown plane: +1, the place as before.
    inline int channel_sense(const std::vector<int>& chan)
    {
        int up = 0;
        for (std::size_t i = 1; i < chan.size(); ++i) {
            up += (chan[i] > chan[i - 1]) - (chan[i] < chan[i - 1]);
        }
        return up < 0 ? -1 : 1;
    }

}

#endif
