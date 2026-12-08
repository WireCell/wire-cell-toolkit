/** @file DepoSetToTdm.h
    @brief Boundary node: IDepoSet to a TDM tensor set with one "depos" tensor.
 */
#ifndef WIRECELL_SPNG_DEPOSETTODTM
#define WIRECELL_SPNG_DEPOSETTODTM

#include "WireCellSpng/IDepoSetToTorchSet.h"
#include "WireCellSpng/ContextBase.h"
#include "WireCellSpng/Logger.h"
#include "WireCellIface/IConfigurable.h"
#include "WireCellUtil/HanaJsonCPP.h"

namespace WireCell::SPNG {
    struct DepoSetToTdmConfig {
        /// Datapath format of the output "depos" tensor.  Metadata keys
        /// available: ident.
        std::string datapath{"/depos/{ident}"};
        /// Floating point type of the output: "float64" or "float32".
        std::string dtype{"float64"};
    };
}
BOOST_HANA_ADAPT_STRUCT(WireCell::SPNG::DepoSetToTdmConfig, datapath, dtype);

namespace WireCell::SPNG {

    /** Convert an IDepoSet into a tensor set holding a "depos" tensor.

        The (N, 7) tensor has the columns of Sim::DepoCol (q, t, x, y, z, L, T)
        from IDepo charge(), time(), pos(), extent_long(), extent_tran().  The
        set ident is the depo set ident.  An empty depo set gives a (0, 7)
        tensor.
     */
    class DepoSetToTdm : public ContextBase, public Logger,
                         public IDepoSetToTorchSet, virtual public IConfigurable {
    public:
        DepoSetToTdm();
        virtual ~DepoSetToTdm() = default;
        virtual bool operator()(const input_pointer& in, output_pointer& out);
        virtual void configure(const WireCell::Configuration& cfg);
        virtual WireCell::Configuration default_configuration() const;
    private:
        DepoSetToTdmConfig m_cfg;
    };
}

#endif
