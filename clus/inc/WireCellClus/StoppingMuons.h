/** pr_ml doc 123 (Xin's O1155, O1158, O1159): stopping muons for the calibration, chosen from the particle tree.
 *
 * A muon that stops in the detector gives the charge per length against the way that is left; the electron of its decay (Michel electron) marks
 * the stop.  Two samples are wanted, each row marked: muons with the electron, and muons without one.  The words are those of the counts of
 * pr_ml doc 123 (d123_PDMUON_QUESTIONS_r1, d123_EDGERULE_QUESTIONS_r1, d123_MUONSHOWER_QUESTIONS_r1); no number is tuned here.
 *
 *   part        pieces joined by "same"; named by the piece that the others hang from
 *   cells       of every piece the first image point in each box of 10 mm, in the frame of the graph
 *   ends        of a part: its two cells farthest from each other; length: their distance
 *   with        a part that hangs from the start, and another one that hangs from it by the link "Michel".  Every such electron is a row
 *   without     a part that hangs from the start and has no such electron, at least `length` long, whose far end from the start lies at least
 *               `face` inside the box and more than `edge` from the first and the last arrival of the readout
 *   stop        with: the end next to the electron; without: the end farther from the start
 *
 * Without the electron a start is needed to tell the stop from the entry; an interaction without one gives no row there.
 * The marks say what a selection can ask further, and leave the choice to the user: see Row.
 * Lengths in mm, charge in electrons.
 */
#ifndef WIRECELLCLUS_STOPPINGMUONS_H
#define WIRECELLCLUS_STOPPINGMUONS_H

#include "WireCellClus/Facade_Grouping.h"
#include "WireCellClus/InterPieces.h"
#include "WireCellClus/ParticleTable.h"
#include "WireCellClus/StopMarks.h"

#include <array>
#include <map>
#include <optional>
#include <string>
#include <vector>

namespace WireCell::Clus::StoppingMuons {

    using InterPieces::Point3;

    struct Settings {
        Point3 low{}, high{};        ///< the box whose sides are the faces of the active volume; the cathode is no face
        std::vector<std::array<double, 2>> arrivals;    ///< per drift volume the raw x of the first and the last arrival that the readout holds; empty: not known
        double length{1000};         ///< a muon without an electron, and a strict one with it, is at least this long
        double face{100};            ///< without an electron: the stop lies at least this far inside the box
        double edge{50};             ///< without an electron: the stop lies farther than this from both arrivals, if they are known
        double near{50};             ///< strict: the electron begins at most this far from an end of the muon
        double step{100};            ///< for Row::along
        std::vector<StopMarks::Ground> grounds;    ///< per drift volume, for the marks of O1189; empty: no marks
    };

    struct Image {
        std::vector<Point3> points;    ///< in the frame of the graph
        std::vector<double> raw_x;     ///< before any time is known
        std::vector<int> volume;       ///< drift volume
        std::vector<int> piece;        ///< row of the particle table, -1: none
    };

    /// By what the stop was told from the entry
    enum By { kNoStop = 0, kFarFromStart = 1, kElectron = 2 };

    struct Row {
        int group{-1};          ///< interaction
        int muon{-1};           ///< the piece that the muon's other pieces hang from
        int electron{-1};       ///< the same of the electron; -1: the sample without it
        int strict{0};          ///< with an electron: the muon is at least Settings::length long and the electron at most Settings::near from one of its ends
        int direct{0};          ///< the muon hangs from the start by "primary"; most showers hang by another link
        int stop_by{kNoStop};   ///< By
        double length{0};
        double along{0};        ///< share of the steps between its ends that hold a cell of a track's line; a shower has few
        double face{0};         ///< from the stop to the nearest face, negative outside the box
        double edge{-1};        ///< from the stop to the nearer arrival of its volume, in raw x; -1: not known
        double gap{-1};         ///< from the electron to the nearer end of the muon; -1: no electron
        double q{0}, q_electron{0};
        double entry_x{0}, entry_y{0}, entry_z{0}, stop_x{0}, stop_y{0}, stop_z{0};
        // the marks (O1189), only with Settings::grounds; they change no row and no other column
        double seam{-1};        ///< from the stop to the nearest seam of its drift volume, in y and z; -1: this volume has none
        double dead{-1};        ///< from the stop to the nearest dead area of its drift volume, in y and z, 0 inside; -1: none there
        double cathode{0};      ///< from the stop to the cathode's surface on the side of its drift volume, along x; negative behind it
        double entry_face{0};   ///< from the entry to the nearest face, negative outside the box
    };

    /// starts: by number of the interaction.  Rows by group, muon, electron.
    /// The drift volume of a stop is that of the image point there; x stands after the time, so a stop can lie behind the cathode.
    /// Throws ValueError if sizes do not fit, a point names a piece or a volume that does not exist, or the box is empty.
    std::vector<Row> find(const std::vector<ParticleTable::Row>& tree, const Image& image, const std::map<int, Point3>& starts, const Settings& settings);

    /// The two points farthest from each other, the lower number first, and their distance; of equal distances the lowest numbers.
    struct Ends {
        size_t a{0}, b{0};
        double length{0};
    };
    Ends ends(const std::vector<Point3>& points);

    /// Puts the rows on the grouping as a cloud, and reads them back; empty without one.  The columns of the marks only if asked for.
    void store(Facade::Grouping& grouping, const std::vector<Row>& rows, const std::string& name = "stopping_muons", bool marks = false);
    std::vector<Row> load(const Facade::Grouping& grouping, const std::string& name = "stopping_muons");

}  // namespace WireCell::Clus::StoppingMuons

#endif
