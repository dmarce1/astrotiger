#pragma once

#include <numeric>
#include <ostream>

#include "Util.hpp"

template<int O, int D>
struct TriIndex {
	constexpr TriIndex() = default;
	constexpr TriIndex(TriIndex const&) = default;
	constexpr TriIndex(TriIndex&&) = default;
	constexpr TriIndex& operator=(TriIndex const&) = default;
	constexpr TriIndex& operator=(TriIndex&&) = default;
	constexpr TriIndex(std::array<int, D> const &I) :
			I_(I) {
	}
	constexpr TriIndex& operator++() {
		for (int d = D - 1; d > 0; --d) {
			if (I_[d] > 0) {
				++I_[d - 1];
				int const remaining = I_[d] - 1;
				I_[d] = 0;
				I_.back() = remaining;
				return *this;
			}
		}
		*this = begin(I_[0] + 1);
		return *this;
	}
	constexpr TriIndex operator++(int) {
		auto const rc = *this;
		++*this;
		return rc;
	}
	constexpr TriIndex inc(int d) const {
		TriIndex rc = *this;
		rc.I_[d]++;
		return rc;
	}
	constexpr TriIndex dec(int d) const {
		TriIndex rc = *this;
		rc.I_[d]--;
		return rc;
	}
	constexpr operator int() const {
		int remaining = degree();
		int i = binco(remaining + D, D) - 1;
		for (int d = 1; d < D; ++d) {
			remaining -= I_[d - 1];
			i -= binco(remaining + D - d - 1, D - d);
		}
		return i;
	}
	constexpr int degree() const {
		return std::accumulate(I_.begin(), I_.end(), 0);
	}
	constexpr bool operator==(TriIndex const &other) const {
		return I_ == other.I_;
	}
	constexpr int& operator[](int i) {
		return I_[i];
	}
	constexpr int operator[](int i) const {
		return I_[i];
	}
	static constexpr auto begin(int deg) {
		TriIndex I;
		I.I_.fill(0);
		I.I_.back() = deg;
		return I;
	}
	static constexpr auto end(int deg) {
		return begin(deg + 1);
	}
	static constexpr auto begin() {
		return TriIndex(repeat<D>(0));
	}
	static constexpr auto end() {
		return begin(O);
	}
	static constexpr int count() {
		return binco(O + D - 1, D);
	}
	static constexpr auto size() {
		return D;
	}
private:
	std::array<int, D> I_{};
};

template<int D, int O, int Deg = -1>
static constexpr auto createTriIndexMap() {
	static_assert(Deg < O);
	using index_type = TriIndex<O, D>;
	constexpr int size = Deg < 0 ? index_type::count() : binco(Deg + D - 1, D - 1);
	std::array<index_type, size> map;
	auto I = Deg < 0 ? index_type::begin() : index_type::begin(Deg);
	for (auto &entry : map) {
		entry = I++;
	}
	return map;
}

template<int O, int D>
std::ostream& operator<<(std::ostream &os, TriIndex<O, D> const &I) {
	os << std::to_string(I.degree());
	os << ":(";
	for (int i = 0; i < D; i++) {
		os << std::to_string(I[i]);
		if (i + 1 < D) {
			os << ", ";
		}
	}
	os << ")";
	return os;
}
