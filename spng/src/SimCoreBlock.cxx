/** @file SimCoreBlock.cxx
    @brief simng core: block sparse binned operations.  See Sim/Block.h.
 */
#include "WireCellSpng/Sim/Block.h"

#include <stdexcept>
#include <string>

using torch::indexing::Slice;

namespace WireCell::SPNG::Sim {

    Block::Block(torch::Tensor loc, torch::Tensor dat)
        : location(loc), data(dat)
    {
        if (location.dim() == 1) {
            location = location.unsqueeze(0);
        }
        if (location.dim() != 2) {
            throw std::invalid_argument("Block: location must be (B, D)");
        }
        location = location.to(torch::kInt64);
        const int64_t D = location.size(1);
        if (data.defined()) {
            if (data.dim() == D) {
                data = data.unsqueeze(0);
            }
            if (data.dim() != D+1) {
                throw std::invalid_argument("Block: data must be (B, n_1..n_D), got dim "
                                            + std::to_string(data.dim()) + " for D="
                                            + std::to_string(D));
            }
            if (data.size(0) != location.size(0)) {
                throw std::invalid_argument("Block: batch size mismatch between location and data");
            }
        }
    }

    std::vector<int64_t> Block::shape() const
    {
        auto s = data.sizes().vec();
        s.erase(s.begin());
        return s;
    }

    namespace {

        /// Row-major strides of a shape.
        std::vector<int64_t> strides_of(const std::vector<int64_t>& shape)
        {
            std::vector<int64_t> st(shape.size(), 1);
            for (int64_t d = (int64_t)shape.size() - 2; d >= 0; --d) {
                st[d] = st[d+1] * shape[d+1];
            }
            return st;
        }

        /// The absolute grid coordinate along dimension d of every element of
        /// every box, as a tensor broadcastable to (B, n_1, ..., n_D).
        torch::Tensor coord_along(const Block& block, int64_t d)
        {
            const int64_t D = block.vdim();
            const int64_t B = block.nbatches();
            auto shp = block.shape();
            std::vector<int64_t> lshape(D+1, 1);
            lshape[0] = B;
            std::vector<int64_t> ashape(D+1, 1);
            ashape[d+1] = shp[d];
            auto loc = block.location.index({Slice(), d}).view(lshape);
            auto ar = torch::arange(shp[d], block.location.options()).view(ashape);
            return loc + ar;
        }

        void check_chunk_shape(const Block& block, const std::vector<int64_t>& cs)
        {
            if ((int64_t)cs.size() != block.vdim()) {
                throw std::invalid_argument("chunk shape has wrong number of dimensions");
            }
            for (auto c : cs) {
                if (c <= 0) {
                    throw std::invalid_argument("chunk shape must be positive");
                }
            }
        }

        /// Shared engine of chunkify() and chunksum().  If per_batch, the
        /// batch index is part of the chunk key so boxes are not summed.
        Block retile(const Block& block, const std::vector<int64_t>& cs,
                     bool per_batch, double threshold)
        {
            check_chunk_shape(block, cs);
            const int64_t D = block.vdim();
            const int64_t B = block.nbatches();
            auto shp = block.shape();
            auto iopts = block.location.options();
            if (B == 0) {
                std::vector<int64_t> dshape = cs;
                dshape.insert(dshape.begin(), 0);
                return Block(torch::zeros({0, D}, iopts),
                             torch::zeros(dshape, block.data.options()));
            }

            // Tile range per dimension.
            std::vector<int64_t> tmin(D), extent(D);
            for (int64_t d = 0; d < D; ++d) {
                auto ld = block.location.index({Slice(), d});
                const int64_t lo = ld.min().item<int64_t>();
                const int64_t hi = ld.max().item<int64_t>() + shp[d] - 1;
                const int64_t tlo = (int64_t)std::floor((double)lo / cs[d]);
                const int64_t thi = (int64_t)std::floor((double)hi / cs[d]);
                tmin[d] = tlo;
                extent[d] = thi - tlo + 1;
            }
            auto kstride = strides_of(extent);
            auto cstride = strides_of(cs);
            int64_t ntiles = 1;
            for (auto e : extent) ntiles *= e;
            int64_t csize = 1;
            for (auto c : cs) csize *= c;

            torch::Tensor key, inoff;
            for (int64_t d = 0; d < D; ++d) {
                auto c = coord_along(block, d);
                auto tile = torch::floor_divide(c, cs[d]);
                auto off = c - tile * cs[d];
                auto k = (tile - tmin[d]) * kstride[d];
                auto o = off * cstride[d];
                key = key.defined() ? key + k : k;
                inoff = inoff.defined() ? inoff + o : o;
            }
            std::vector<int64_t> full(shp);
            full.insert(full.begin(), B);
            key = key.expand(full);
            inoff = inoff.expand(full);
            if (per_batch) {
                std::vector<int64_t> bshape(D+1, 1);
                bshape[0] = B;
                auto bi = torch::arange(B, iopts).view(bshape) * ntiles;
                key = key + bi;
            }
            key = key.reshape({-1});
            inoff = inoff.reshape({-1});

            auto [uniq, inv] = torch::_unique(key, /*sorted=*/true, /*return_inverse=*/true);
            const int64_t nu = uniq.size(0);

            auto flat = torch::zeros({nu * csize}, block.data.options());
            flat.index_add_(0, inv * csize + inoff, block.data.reshape({-1}));
            std::vector<int64_t> oshape(cs);
            oshape.insert(oshape.begin(), nu);
            auto out = flat.view(oshape);

            // Tile keys back to chunk locations.
            auto rem = per_batch ? torch::remainder(uniq, ntiles) : uniq;
            std::vector<torch::Tensor> cols;
            for (int64_t d = 0; d < D; ++d) {
                auto t = torch::floor_divide(rem, kstride[d]);
                rem = rem - t * kstride[d];
                cols.push_back((t + tmin[d]) * cs[d]);
            }
            auto loc = torch::stack(cols, 1);

            Block ret(loc, out);
            if (threshold >= 0) {
                std::vector<int64_t> dims;
                for (int64_t d = 1; d <= D; ++d) dims.push_back(d);
                auto keep = (out.abs() > threshold).flatten(1).any(1);
                ret = Block(loc.index({keep}), out.index({keep}));
            }
            return ret;
        }
    }

    Block chunkify(const Block& block, const std::vector<int64_t>& chunk_shape)
    {
        return retile(block, chunk_shape, true, -1.0);
    }

    Block chunksum(const Block& block, const std::vector<int64_t>& chunk_shape, double threshold)
    {
        return retile(block, chunk_shape, false, threshold);
    }

    Block accumulate(const Block& chunks, double threshold)
    {
        if (chunks.empty()) {
            return chunks;
        }
        auto [uniq, inv, counts] = torch::unique_dim(chunks.location, 0, /*sorted=*/true,
                                                     /*return_inverse=*/true);
        auto shp = chunks.shape();
        std::vector<int64_t> oshape(shp);
        oshape.insert(oshape.begin(), uniq.size(0));
        auto out = torch::zeros(oshape, chunks.data.options());
        out.index_add_(0, inv, chunks.data);
        if (threshold < 0) {
            return Block(uniq, out);
        }
        auto keep = (out.abs() > threshold).flatten(1).any(1);
        return Block(uniq.index({keep}), out.index({keep}));
    }

    Block concat(const std::vector<Block>& blocks)
    {
        if (blocks.empty()) {
            throw std::invalid_argument("concat: no blocks");
        }
        std::vector<torch::Tensor> locs, dats;
        for (const auto& b : blocks) {
            locs.push_back(b.location);
            dats.push_back(b.data);
        }
        return Block(torch::cat(locs, 0), torch::cat(dats, 0));
    }

    std::vector<Block> split(const Block& block, int64_t batch_size)
    {
        if (batch_size <= 0) {
            throw std::invalid_argument("split: batch_size must be positive");
        }
        std::vector<Block> ret;
        const int64_t B = block.nbatches();
        for (int64_t start = 0; start < B; start += batch_size) {
            const int64_t step = std::min(start + batch_size, B) - start;
            ret.emplace_back(block.location.narrow(0, start, step),
                             block.data.narrow(0, start, step));
        }
        return ret;
    }

    Block slice(const Block& block, const std::vector<int64_t>& start,
                const std::vector<int64_t>& size)
    {
        const int64_t D = block.vdim();
        if ((int64_t)start.size() != D || (int64_t)size.size() != D) {
            throw std::invalid_argument("slice: wrong number of dimensions");
        }
        auto dat = block.data;
        for (int64_t d = 0; d < D; ++d) {
            dat = dat.narrow(d+1, start[d], size[d]);
        }
        auto off = torch::tensor(start, block.location.options());
        return Block(block.location + off.unsqueeze(0), dat);
    }

    std::pair<std::vector<int64_t>, std::vector<int64_t>> bounds(const Block& block)
    {
        const int64_t D = block.vdim();
        std::vector<int64_t> origin(D, 0), shape(D, 0);
        if (block.empty()) {
            return {origin, shape};
        }
        auto shp = block.shape();
        auto lo = std::get<0>(block.location.min(0)).cpu();
        auto hi = std::get<0>(block.location.max(0)).cpu();
        for (int64_t d = 0; d < D; ++d) {
            origin[d] = lo[d].item<int64_t>();
            shape[d] = hi[d].item<int64_t>() + shp[d] - origin[d];
        }
        return {origin, shape};
    }

    torch::Tensor to_dense(const Block& block,
                           const std::vector<int64_t>& origin,
                           const std::vector<int64_t>& shape)
    {
        const int64_t D = (int64_t)shape.size();
        int64_t total = 1;
        for (auto s : shape) total *= s;
        auto dopts = block.data.defined() ? block.data.options() : torch::TensorOptions();
        auto flat = torch::zeros({total}, dopts);
        if (block.empty()) {
            return flat.view(shape);
        }
        if (block.vdim() != D || (int64_t)origin.size() != D) {
            throw std::invalid_argument("to_dense: dimension mismatch");
        }
        auto st = strides_of(shape);
        torch::Tensor idx, ok;
        for (int64_t d = 0; d < D; ++d) {
            auto c = coord_along(block, d) - origin[d];
            auto okd = (c >= 0) & (c < shape[d]);
            auto k = c * st[d];
            idx = idx.defined() ? idx + k : k;
            ok = ok.defined() ? ok & okd : okd;
        }
        auto full = block.data.sizes().vec();
        idx = idx.expand(full).reshape({-1});
        ok = ok.expand(full).reshape({-1});
        auto vals = block.data.reshape({-1});
        flat.index_add_(0, idx.index({ok}), vals.index({ok}));
        return flat.view(shape);
    }

}
