#pragma once

#include <cmath>
#include <stdexcept>
#include <string>

#include "core_types.hpp"
#include "random_walks/random_walks.hpp"
#include "volume/volume_cooling_balls.hpp"
#include "volume/volume_cooling_gaussians.hpp"

struct VolumeResult {
    double volume     = 0.0;
    double log_volume = 0.0;
    bool   ok         = false;
};

// Cooling balls method
template <typename Polytope_t, typename RNG_t>
inline VolumeResult compute_volume_cooling_balls(const Polytope_t& P, double error = 0.1)
{
    VolumeResult res;
    Polytope_t Pcopy = P;
    unsigned int walk_len = 10 + Pcopy.dimension() / 10;

    auto out = volume_cooling_balls<BallWalk, RNG_t, Polytope_t>(Pcopy, error, walk_len);
    res.volume     = out.second;
    res.log_volume = std::log(out.second);
    res.ok         = std::isfinite(out.second) && out.second > 0.0;
    return res;
}

template <typename Polytope_t, typename RNG_t>
inline VolumeResult compute_volume_cooling_gaussians(const Polytope_t& P, double error = 0.1)
{
    VolumeResult res;
    Polytope_t Pcopy = P;
    unsigned int walk_len = 10 + Pcopy.dimension() / 10;

    double v = volume_cooling_gaussians<GaussianCDHRWalk, RNG_t>(Pcopy, error, walk_len);
    res.volume     = v;
    res.log_volume = std::log(v);
    res.ok         = std::isfinite(v) && v > 0.0;
    return res;
}

// We can add future methods here
template <typename Polytope_t, typename RNG_t>
inline VolumeResult compute_volume(const std::string& method, const Polytope_t& P, double error = 0.1)
{
    if (method == "cooling_balls") {
        return compute_volume_cooling_balls<Polytope_t, RNG_t>(P, error);
    }
    if (method == "cooling_gaussians") {
        return compute_volume_cooling_gaussians<Polytope_t, RNG_t>(P, error);
    }
    throw std::runtime_error("Unknown volume_method: " + method);
}