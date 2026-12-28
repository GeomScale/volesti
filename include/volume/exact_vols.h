// VolEsti (volume computation and sampling library)

// Copyright (c) 2012-2018 Vissarion Fisikopoulos
// Copyright (c) 2018 Apostolos Chalkis

//Contributed and/or modified by Repouskos Panagiotis, as part of Google Summer of Code 2019 program.

// Licensed under GNU LGPL.3, see LICENCE file

#ifndef ZONOTOPE_EXACT_VOL_H
#define ZONOTOPE_EXACT_VOL_H

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>

// From rosetta code at http://rosettacode.org/wiki/Combinations#C.2B.2B
// We made some adjustments to vectorize the output
// Compute all the N combinations from N elements
inline std::vector< std::vector<int> > comb(int N, int K)
{
    std::string bitmask(K, 1); // K leading 1's
    bitmask.resize(N, 0); // N-K trailing 0's
    std::vector<int> iter_comb(K,0);
    std::vector<std::vector<int> > combs;
    int count;

    // print integers and permute bitmask
    do {
        count = 0;
        for (int i = 0; i < N; ++i) // [0..N-1] integers
        {
            if (bitmask[i]){
                iter_comb[count] = i;
                count++;
            }
        }
        combs.push_back(iter_comb);
    } while (std::prev_permutation(bitmask.begin(), bitmask.end()));
    return combs;
}


template <typename NT, typename Polytope>
NT exact_zonotope_vol(const Polytope &ZP){

    typedef typename Polytope::MT 	MT;

    int n = ZP.dimension(), k = ZP.num_of_generators();
    MT V = ZP.get_mat().transpose(), SubV(n,n);
    NT vol = 0.0;
    if (k < n) return vol;

    // vol = 2^n * sum of |det| over all n-subsets of the k generators
    std::string bitmask(n, 1);
    bitmask.resize(k, 0);
    do {
        for (int i = 0, col = 0; i < k; ++i) {
            if (bitmask[i]) SubV.col(col++) = V.col(i);
        }
        vol += std::abs(SubV.determinant());
    } while (std::prev_permutation(bitmask.begin(), bitmask.end()));

    return std::pow(NT(2), n) * vol;
}

template <typename NT>
NT vol_Ali(std::vector<NT> &plane, const NT &zit, const unsigned int dim) {

    unsigned int i, J = 0, K = 0, k;
    std::vector <NT> Y(dim, 0.0), X(dim, 0.0), a(dim + 1, 0.0);

    for (i = 0; i < dim; i++) {

        if (plane[i] + zit < 0) {
            X[J] = plane[i] + zit;
            J++;
        } else {
            Y[K] = plane[i] + zit;
            K++;
        }
    }

    a[0] = 1.0;
    if (J>0) {
        for (i = 0; i < J; i++) {
            for (k = 0; k < K; k++) {
                a[k+1] = (Y[k] * a[k+1] - X[i] * a[k]) / (Y[k] - X[i]);
            }
        }
    }
    return a[K];
}

#endif
