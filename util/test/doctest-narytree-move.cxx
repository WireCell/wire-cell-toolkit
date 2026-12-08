// Moving an NaryTree::Node must re-parent its children so that traversal
// from the moved-to node visits all of them.
#include "WireCellUtil/NaryTree.h"
#include "WireCellUtil/doctest.h"

#include <vector>

using namespace WireCell::NaryTree;

TEST_CASE("narytree move reparents children") {
    Node<int> root(0);
    root.insert(1);
    root.insert(2);
    root.insert(3)->insert(4);

    auto values = [](const Node<int>& n) {
        std::vector<int> v;
        for (const auto& node : n.depth()) v.push_back(node.value);
        return v;
    };
    const std::vector<int> want{0, 1, 2, 3, 4};
    REQUIRE(values(root) == want);

    Node<int> moved(std::move(root));
    CHECK(values(moved) == want);
    for (const auto& child : moved.children()) {
        CHECK(child->parent == &moved);
    }

    Node<int> assigned;
    assigned = std::move(moved);
    CHECK(values(assigned) == want);
    for (const auto& child : assigned.children()) {
        CHECK(child->parent == &assigned);
    }
}
