// SPDX-License-Identifier: GPL-3.0-only
#pragma once
#include "signal.hpp"
#include <new>

namespace pcbphys::core::abi {
inline void check(bool ok) {
    if (!ok) throw std::invalid_argument("Invalid dimensions or pointer");
}

template<class Fn> int invoke(Fn&& fn) noexcept {
    try {
        fn();
        return PCBPHYS_SI_OK;
    } catch (const si::Error& error) {
        return error.code;
    } catch (const std::invalid_argument&) {
        return PCBPHYS_SI_INVALID;
    } catch (const std::bad_alloc&) {
        return PCBPHYS_SI_RESOURCE;
    } catch (...) {
        return PCBPHYS_SI_NUMERICAL;
    }
}

inline pcbphys_reuse counts(const Reuse& s) {
    return {s.calculated, s.reused, s.joined, s.rebuilds, s.bypasses};
}

inline void push(double*& dst, si::Complex value) {
    *dst++ = value.real();
    *dst++ = value.imag();
}
} // namespace pcbphys::core::abi
