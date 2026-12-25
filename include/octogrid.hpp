// HPX components and location indices for the adaptive grid.
#pragma once

#include <array>
#include <bit>
#include <climits>
#include <cstdint>
#include <limits>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/future.hpp>
#include <hpx/include/components.hpp>

#include "face.hpp"

template <typename T>
int mostSignificantBit(T value) {
    constexpr T kMaxBit = T(CHAR_BIT * sizeof(T)) - T(1);
    return T(kMaxBit - std::countl_zero(value));
}

template <typename>
struct OctogridClient;

template <int dimensions>
struct AmrLocationId {
    using ChildType = Child<dimensions>;
    using Integer = uint64_t;
    using FaceType = Face<dimensions>;
    static constexpr Integer kZero = Integer(0);
    static constexpr Integer kOne = Integer(1);
    static constexpr Integer kDimCount = Integer(dimensions);
    AmrLocationId()
      : bits_(1) {}
    AmrLocationId getChild(ChildType child) const {
        if (bits_ > (std::numeric_limits<Integer>::max() >> kDimCount)) {
            throw std::overflow_error("AMR refinement exceeds the location ID capacity");
        }
        AmrLocationId cid = *this;
        cid.bits_ <<= Integer(dimensions);
        cid.bits_ |= Integer(child);
        return cid;
    }
    Integer level() const {
        int const msb = mostSignificantBit(bits_);
        return msb / kDimCount;
    }
    Integer operator[](Integer dim) const {
        Integer loc = kZero;
        for (Integer bits = bits_, bit = kOne; bits > kOne; bits >>= kDimCount, bit <<= 1) {
            if ((bits >> dim) & kOne) {
                loc |= bit;
            }
        }
        return loc;
    }
    bool isOuterBound(FaceType face) const {
        Integer const loc = operator[](face.dimension());
        Integer const lev = level();
        if (lev && (face.direction() > 0)) {
            Integer const maxValue = (kOne << lev) - kOne;
            return loc == maxValue;
        } else {
            return loc == kZero;
        }
    }

private:
    Integer bits_;    // Root bit followed by one child index per level.
};

enum class BoundaryType : int {
    domainDecomposition,       // Neighbor at the same level.
    adaptiveMeshRefinement,    // Neighbor at another level.
    physical                   // External boundary of the simulation domain.
};

template <typename Subgrid>
struct OctogridServer : public hpx::components::component_base<OctogridServer<Subgrid>> {
    template <typename T>
    using State = typename Subgrid::template State<T>;
    using Type = typename Subgrid::Type;
    using RungeKutta = typename Subgrid::RungeKutta;
    static constexpr int kDimensionCount = Subgrid::kDimensionCount;
    static constexpr int kInteriorWidth = Subgrid::kInteriorWidth;
    static constexpr int kModeCount = Subgrid::kModeCount;
    static constexpr int kSiblingCount = 2 * kDimensionCount;
    static constexpr int kChildCount = 1 << kDimensionCount;
    static constexpr int kChildrenPerFace = 1 << (kDimensionCount - 1);
    using FaceType = Face<Subgrid::kDimensionCount>;
    using ChildType = Child<Subgrid::kDimensionCount>;
    using FaceChildType = Child<kDimensionCount - 1>;
    using SiblingVector = std::array<OctogridClient<Subgrid>, kSiblingCount>;
    using ChildrenVector = std::array<OctogridClient<Subgrid>, kChildCount>;
    using FaceChildrenVector = std::array<OctogridClient<Subgrid>, kChildrenPerFace>;
    using OctogridType = OctogridClient<Subgrid>;
    using LocationType = AmrLocationId<kDimensionCount>;

    static OctogridType createRoot();

    OctogridServer();
    FaceChildrenVector getFaceChildren(Face<kDimensionCount> face) const;                   //
    void refine();                                                                          //
    void set(LocationType, SiblingVector&&);                                                //
    HPX_DEFINE_COMPONENT_ACTION(OctogridServer, getFaceChildren, getFaceChildrenAction);    //
    HPX_DEFINE_COMPONENT_ACTION(OctogridServer, refine, refineAction);                      //
    HPX_DEFINE_COMPONENT_ACTION(OctogridServer, set, setAction);                            //

private:
    std::array<BoundaryType, kSiblingCount> boundaryType_;    // Coupling at each face.
    ChildrenVector children_;                                 // Child components in bit order.
    bool isLeaf_;                                             // True before refinement.
    LocationType location_;                                   // Location in the refinement tree.
    SiblingVector siblings_;                                  // Neighbor component at each face.
    std::shared_ptr<Subgrid> subgrid_;                        // Local DG block.
};

template <typename Subgrid>
struct OctogridClient
  : public hpx::components::client_base<OctogridClient<Subgrid>, OctogridServer<Subgrid>> {
    using BaseType = hpx::components::client_base<OctogridClient<Subgrid>, OctogridServer<Subgrid>>;
    using ServerType = OctogridServer<Subgrid>;
    static constexpr int kDimensionCount = Subgrid::kDimensionCount;
    hpx::future<typename ServerType::FaceChildrenVector> getFaceChildren(
        Face<kDimensionCount> face) const {
        return hpx::async<typename ServerType::getFaceChildrenAction>(this->get_id(), face);
    }
    hpx::future<void> refine() const {
        return hpx::async<typename ServerType::refineAction>(this->get_id());
    }
    hpx::future<void> set(typename ServerType::LocationType location,
        typename ServerType::SiblingVector&& sibs) const {
        return hpx::async<typename ServerType::setAction>(
            this->get_id(), location, std::move(sibs));
    }
    bool operator==(hpx::id_type const& other) const {
        // A coarser neighbor returns default clients for the missing face children.
        return this->valid() ? this->get_id() == other : other == hpx::invalid_id;
    }
    OctogridClient() = default;
    OctogridClient(hpx::future<hpx::id_type>&& gid)
      : BaseType(std::move(gid)) {}
    explicit OctogridClient(hpx::id_type&& id)
      : BaseType(std::move(id)) {}
};

template <typename Subgrid>
OctogridServer<Subgrid>::OctogridServer() {
    boundaryType_.fill(BoundaryType::adaptiveMeshRefinement);
    isLeaf_ = true;
}

template <typename Subgrid>
typename OctogridServer<Subgrid>::OctogridType OctogridServer<Subgrid>::createRoot() {
    OctogridType root = hpx::new_<OctogridServer>(hpx::find_here());
    SiblingVector siblings;
    siblings.fill(root);
    root.set(LocationType(), std::move(siblings)).get();
    return root;
}

template <typename Subgrid>
typename OctogridServer<Subgrid>::FaceChildrenVector OctogridServer<Subgrid>::getFaceChildren(
    Face<OctogridServer<Subgrid>::kDimensionCount> face) const {
    FaceChildrenVector faceChildren;
    for (FaceChildType to = FaceChildType::begin(); to < FaceChildType::end(); to++) {
        Child<kDimensionCount> const from(to, face);
        faceChildren[to] = children_[from];
    }
    return faceChildren;
}

template <typename Subgrid>
void OctogridServer<Subgrid>::refine() {
    if (!isLeaf_) {
        return;
    }
    // Check the depth before publishing any child components.
    location_.getChild(ChildType::begin());
    std::array<std::array<OctogridType, kSiblingCount>, kChildCount> siblingsOfChildren;
    std::vector<hpx::future<FaceChildrenVector>> siblingFutures;
    std::vector<hpx::future<void>> childFutures;
    childFutures.reserve(kChildCount);
    siblingFutures.reserve(kSiblingCount);
    for (ChildType child = ChildType::begin(); child != ChildType::end(); child++) {
        children_[child] = hpx::new_<OctogridServer>(hpx::find_here());
    }
    for (FaceType face = FaceType::begin(); face != FaceType::end(); face++) {
        if (boundaryType_[face] == BoundaryType::domainDecomposition) {
            siblingFutures.push_back(siblings_[face].getFaceChildren(face.flip()));
        }
    }
    for (ChildType child = ChildType::begin(); child != ChildType::end(); child++) {
        for (int dim = 0; dim < kDimensionCount; dim++) {
            siblingsOfChildren[child][FaceType(dim, -child.direction(dim))] =
                children_[child.flip(dim)];
        }
    }
    for (FaceType face = FaceType::count() - 1; face >= 0; face--) {
        if (boundaryType_[face] == BoundaryType::domainDecomposition) {
            auto const theseSiblings = siblingFutures.back().get();
            siblingFutures.pop_back();
            for (FaceChildType from = FaceChildType::begin(); from < FaceChildType::end(); from++) {
                Child<kDimensionCount> const to(from, face);
                siblingsOfChildren[to][face] = theseSiblings[from];
            }
        }
    }
    for (ChildType childId = ChildType::begin(); childId != ChildType::end(); childId++) {
        childFutures.push_back(children_[childId].set(
            location_.getChild(childId), std::move(siblingsOfChildren[childId])));
    }
    hpx::wait_all(childFutures.begin(), childFutures.end());
    isLeaf_ = false;
}

template <typename Subgrid>
void OctogridServer<Subgrid>::set(typename OctogridServer<Subgrid>::LocationType location,
    typename OctogridServer<Subgrid>::SiblingVector&& sibs) {
    if (!isLeaf_) {
        throw std::logic_error("Cannot reassign a refined AMR block");
    }
    location_ = location;
    siblings_ = std::move(sibs);
    for (FaceType face = FaceType::begin(); face != FaceType::end(); face++) {
        boundaryType_[face] = siblings_[face] == hpx::invalid_id ?
            BoundaryType::adaptiveMeshRefinement : BoundaryType::domainDecomposition;
    }
}
