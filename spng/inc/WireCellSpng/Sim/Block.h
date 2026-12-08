/** @file Block.h
    @brief simng core: the block sparse binned (BSB) representation.

    A port of tred's blocking.Block, sparse.SGrid/chunkify and
    chunking.accumulate to libtorch.

    A Block is a batch of B equal-shape rectangular boxes of D dimensions
    located on an integer grid.  The location of each box is the grid index of
    its lower corner.  Grid index i of an axis covers the half-open interval
    [origin + i*spacing, origin + (i+1)*spacing); the physical meaning of the
    grid is carried outside of the Block.

    This is simng core code: torch and the standard library only.
 */
#ifndef WIRECELL_SPNG_SIM_BLOCK
#define WIRECELL_SPNG_SIM_BLOCK

#include "WireCellSpng/Torch.h"

#include <vector>
#include <cstdint>

namespace WireCell::SPNG::Sim {

    /// @brief A batch of equal-shape boxes on an integer grid.
    struct Block {
        /// int64 (B, D) grid index of each box's lower corner.
        torch::Tensor location;
        /// (B, n_1, ..., n_D) values on the boxes.
        torch::Tensor data;

        Block() = default;
        /// Construct, checking that location and data are consistent.
        Block(torch::Tensor location, torch::Tensor data);

        /// Number of spatial dimensions D.
        int64_t vdim() const { return location.size(1); }
        /// Number of boxes B.
        int64_t nbatches() const { return location.size(0); }
        /// The common box shape (n_1, ..., n_D).
        std::vector<int64_t> shape() const;
        /// True if the block holds no boxes.
        bool empty() const { return !location.defined() || location.size(0) == 0; }
    };

    /** @brief Re-tile a block into grid-aligned chunks of the given shape.

        Each box is cut into the chunks of the super-grid of spacing
        chunk_shape that it touches.  Chunks from different boxes are NOT
        summed (the output may hold several chunks at one location).  Every
        returned location is an integer multiple of chunk_shape.

        This is tred's sparse.chunkify (the "chunkify2" algorithm: only
        touched chunks are made).
    */
    Block chunkify(const Block& block, const std::vector<int64_t>& chunk_shape);

    /** @brief Sum chunks that share a location.

        Chunks whose maximum absolute value is not above threshold are
        dropped.  A negative threshold keeps all.  This is tred's
        chunking.accumulate, but with a configurable threshold (tred hard-codes
        1e-3, see tred examination BUG-03).
    */
    Block accumulate(const Block& chunks, double threshold = -1.0);

    /** @brief chunkify() and accumulate() in one pass.

        Every element of every box is scattered directly into the
        grid-aligned chunk that holds it and overlaps are summed.  The result
        is equal to accumulate(chunkify(block, chunk_shape), threshold) but
        never holds the un-summed chunks.
    */
    Block chunksum(const Block& block, const std::vector<int64_t>& chunk_shape,
                   double threshold = -1.0);

    /** @brief Concatenate blocks of a common box shape along the batch. */
    Block concat(const std::vector<Block>& blocks);

    /** @brief Split a block into blocks of at most batch_size boxes.

        The results are narrow() views; no data is copied.  This is tred's
        iter_chunk_block.
    */
    std::vector<Block> split(const Block& block, int64_t batch_size);

    /** @brief Restrict a block to a box view [start, start+size) per dimension.

        The returned block's data is a view and its location is shifted by
        start.  This is tred's apply_slice.
    */
    Block slice(const Block& block, const std::vector<int64_t>& start,
                const std::vector<int64_t>& size);

    /** @brief Scatter-add a block into a dense tensor.

        The dense tensor spans grid indices [origin, origin + shape).  Box
        elements outside of it are dropped.  Overlaps are summed.
    */
    torch::Tensor to_dense(const Block& block,
                           const std::vector<int64_t>& origin,
                           const std::vector<int64_t>& shape);

    /** @brief The smallest dense grid index span covering all boxes.

        Returns (origin, shape).
    */
    std::pair<std::vector<int64_t>, std::vector<int64_t>> bounds(const Block& block);

}

#endif
