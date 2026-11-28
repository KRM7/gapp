/* Copyright (c) 2022 Krisztián Rugási. Subject to the MIT License. */

#include "permutation.hpp"
#include "../core/candidate.hpp"
#include "../utility/rng.hpp"
#include "../utility/algorithm.hpp"
#include <numeric>

namespace gapp
{
    Chromosome<PermutationGene> GaTraits<PermutationGene>::randomChromosome(size_t chrom_len)
    {
        Chromosome<PermutationGene> chrom(chrom_len);
        std::iota(chrom.begin(), chrom.end(), PermutationGene{ 0 });
        detail::shuffle(chrom.begin(), chrom.end(), rng::prng.generator());

        return chrom;
    }

} // namespace gapp
