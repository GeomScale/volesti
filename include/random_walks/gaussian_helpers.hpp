#ifndef GAUSSIAN_HELPERS_HPP
#define GAUSSIAN_HELPERS_HPP

#define EXP_CHORD_TOLERENCE 0.00000001

// evaluate the pdf of point p
template <typename Point, typename NT>
NT eval_exp(Point const& p, NT const& a)
{
    return std::exp(-a * p.squared_length());
}
template <typename Point, typename NT, typename MT>
NT eval_exp(Point const& p, MT const& inv_covariance_matrix, NT const& a_next, NT const& a_curr)
{
    Eigen::Matrix<NT, Eigen::Dynamic, 1> dist_vector = p.getCoefficients();
    NT mahalanobis_dist = dist_vector.transpose() * inv_covariance_matrix * dist_vector;
    NT log_ratio = (a_curr - a_next) * mahalanobis_dist;
    return std::exp(log_ratio);
}

// Draw t from the density proportional to exp(-a t^2) on [l, u], l <= u.
//
// The draw is exact, and its expected cost is bounded wherever [l, u] lies,
// also far in a tail of the Gaussian: every exponent is taken relative to the
// largest density on [l, u], so nothing underflows.
// - [l, u] contains 0: rejection from the Gaussian if the interval is at least
//   two standard deviations long, else from the uniform distribution on
//   [l, u].
// - [l, u] on one side of 0: rejection from an exponential proposal (Robert,
//   "Simulation of truncated normal variables", Statistics and Computing 5,
//   1995) if the interval is long, else from the uniform distribution on
//   [l, u].
// In every case a proposal is accepted with probability above 0.47.
template <typename NT, typename RandomNumberGenerator>
NT truncated_gaussian_sample(NT const& l,
                             NT const& u,
                             NT const& a,
                             RandomNumberGenerator& rng)
{
    if (!(l < u))
    {
        return l;
    }

    // an almost flat density: uniform proposal, density relative to its
    // largest value on [l, u], at the point m of [l, u] closest to 0
    if (!(a > EXP_CHORD_TOLERENCE))
    {
        const NT m = (l > NT(0)) ? l : ((u < NT(0)) ? u : NT(0));
        while (true)
        {
            const NT r = rng.sample_urdist();
            const NT t = (NT(1) - r) * l + r * u;
            if (rng.sample_urdist() < std::exp(-a * (t * t - m * m)))
            {
                return t;
            }
        }
    }

    const NT sd = NT(1) / std::sqrt(NT(2) * a);

    if (l < NT(0) && u > NT(0))
    {
        if (u - l >= NT(2) * sd)
        {
            while (true)
            {
                const NT t = rng.sample_ndist() * sd;
                if (t >= l && t <= u)
                {
                    return t;
                }
            }
        }
        while (true)
        {
            const NT r = rng.sample_urdist();
            const NT t = (NT(1) - r) * l + r * u;
            if (rng.sample_urdist() < std::exp(-a * t * t))
            {
                return t;
            }
        }
    }

    // one side of 0: reduce to the standard Gaussian on [lo, up], 0 <= lo
    const NT sign = (l >= NT(0)) ? NT(1) : NT(-1);
    const NT lo = ((l >= NT(0)) ? l : -u) / sd;
    const NT up = ((l >= NT(0)) ? u : -l) / sd;
    // the optimal rate of the exponential proposal
    const NT alpha = (lo + std::sqrt(lo * lo + NT(4))) / NT(2);
    NT x;
    if ((up - lo) * alpha >= NT(1))
    {
        while (true)
        {
            x = lo - std::log(NT(1) - rng.sample_urdist()) / alpha;
            if (x <= up && rng.sample_urdist()
                               <= std::exp(-(x - alpha) * (x - alpha) / NT(2)))
            {
                break;
            }
        }
    }
    else
    {
        while (true)
        {
            const NT r = rng.sample_urdist();
            x = (NT(1) - r) * lo + r * up;
            if (rng.sample_urdist() < std::exp(-(x - lo) * (x + lo) / NT(2)))
            {
                break;
            }
        }
    }
    return sign * sd * x;
}

#endif // GAUSSIAN_HELPERS_HPP
