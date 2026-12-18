// Encode oriented faces and child positions in a Cartesian refinement tree.
/******************************************************************************
 Copyright (C) 2024  Dominic C. Marcello
 *******************************************************************************/

#ifndef INCLUDE_FACE_HPP_
#define INCLUDE_FACE_HPP_

#include <cstdint>

template <int8_t dimensions>
struct Face {
    static constexpr int8_t kOne = int8_t(1);
    Face() = default;
    Face(int8_t f)
      : face_(f) {}
    Face(int8_t dim, int8_t dir) {
        face_ = (dim << kOne) ^ ((dir + kOne) >> kOne);
    }
    Face& operator=(int8_t f) {
        face_ = f;
        return *this;
    }
    Face<dimensions>& operator++() {
        face_++;
        return *this;
    }
    Face<dimensions> operator++(int) {
        auto rc = *this;
        face_++;
        return rc;
    }
    Face<dimensions>& operator--() {
        face_--;
        return *this;
    }
    Face<dimensions> operator--(int) {
        auto rc = *this;
        face_--;
        return rc;
    }
    Face flip() const {
        Face f;
        f.face_ = face_ ^ kOne;
        return f;
    }
    int8_t dimension() const {
        return face_ >> kOne;
    }
    int8_t direction() const {
        return ((face_ & kOne) << kOne) - kOne;
    }
    operator int8_t() const {
        return face_;
    }
    static constexpr int8_t count() {
        return 2 * dimensions;
    }
    static constexpr Face begin() {
        Face f;
        f.face_ = 0;
        return f;
    }
    static constexpr Face end() {
        Face f;
        f.face_ = count();
        return f;
    }

private:
    int8_t face_;    // Twice the axis index plus the positive-side bit.
};

template <int8_t dimensions>
struct Child {
    static constexpr int8_t kZero = int8_t(0);
    static constexpr int8_t kOne = int8_t(1);
    Child() = default;
    Child(int8_t bits)
      : child_(bits) {}
    Child(Child<dimensions - 1> child, Face<dimensions> face) {
        int const dim = face.dimension();
        int const lowerMask = (kOne << dim) - kOne;
        child_ = (child.child_ & lowerMask) | ((face.direction() > kZero) << dim) |
            ((child.child_ & ~lowerMask) << 1);
    }
    Child flip(int8_t dim = -1) const {
        Child c;
        if (dim >= 0) {
            c.child_ = child_ ^ (kOne << dim);
        } else {
            c.child_ = child_ ^ (count() - kOne);
        }
        return c;
    }
    int8_t direction(int8_t dim) const {
        return (((child_ >> dim) & kOne) << kOne) - kOne;
    }
    bool onFace(Face<dimensions> face) const {
        return direction(face.dimension()) == face.direction();
    }
    operator int8_t() const {
        return child_;
    }
    Child<dimensions>& operator++() {
        child_++;
        return *this;
    }
    Child<dimensions> operator++(int) {
        auto rc = *this;
        child_++;
        return rc;
    }
    Child<dimensions>& operator--() {
        child_--;
        return *this;
    }
    Child<dimensions> operator--(int) {
        auto rc = *this;
        child_--;
        return rc;
    }
    static constexpr int8_t count() {
        return kOne << dimensions;
    }
    static constexpr Child begin() {
        Child c;
        c.child_ = 0;
        return c;
    }
    static constexpr Child end() {
        Child c;
        c.child_ = count();
        return c;
    }
    template <int8_t otherDimensions>
    friend class Child;

private:
    int8_t child_;    // One bit per axis, set on the upper half.
};

#endif /* INCLUDE_FACE_HPP_ */
