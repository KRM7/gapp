/* Copyright (c) 2022 Krisztián Rugási. Subject to the MIT License. */

#include "real.hpp"
#include "../core/candidate.hpp"
#include "../utility/rng.hpp"
#include "../utility/utility.hpp"
#include <limits>

namespace gapp
{
    Chromosome<RealGene> GaTraits<RealGene>::randomChromosome(size_t chrom_len, BoundsView<RealGene> bounds)
    {
        GAPP_ASSERT(chrom_len == bounds.size(), "The size of the bounds vector must match the chromosome length.");

        Chromosome<RealGene> chrom(chrom_len);
        for (size_t i = 0; i < chrom.size(); i++)
        {
            GAPP_ASSERT(bounds[i].upper() - bounds[i].lower() <= std::numeric_limits<RealGene>::max(),
                        "Expected finite range for the gene bounds.");

            chrom[i] = rng::randomReal(bounds[i].lower(), bounds[i].upper());
        }

        return chrom;
    }

} // namespace gapp
