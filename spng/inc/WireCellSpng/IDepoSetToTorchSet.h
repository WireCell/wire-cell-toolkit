/** @file IDepoSetToTorchSet.h
    @brief Interface: convert an IDepoSet to an SPNG tensor set.
 */
#ifndef WIRECELL_SPNG_IDEPOSETTOTORCHSET
#define WIRECELL_SPNG_IDEPOSETTOTORCHSET

#include "WireCellIface/IFunctionNode.h"
#include "WireCellIface/IDepoSet.h"
#include "WireCellSpng/ITorchTensorSet.h"

namespace WireCell::SPNG {

    /// A depo set to torch tensor set function node.
    class IDepoSetToTorchSet : public IFunctionNode<IDepoSet, ITorchTensorSet> {
    public:
        virtual ~IDepoSetToTorchSet() {};
        virtual std::string signature() { return typeid(IDepoSetToTorchSet).name(); }
    };

}

#endif
