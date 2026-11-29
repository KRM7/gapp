/* Copyright (c) 2026 Krisztián Rugási. Subject to the MIT License. */

#include <catch2/catch_test_macros.hpp>
#include "gapp.hpp"
#include "test_utils.hpp"

using namespace gapp;
using namespace gapp::stopping;

struct Tradeoff final : public FitnessFunction<RealGene, 1>
{
    FitnessVector invoke(const Candidate<RealGene>& sol) const override
    {
        return { sol.chromosome[0], -sol.chromosome[0] };
    }
};

TEST_CASE("fitness_value_stop_condition", "[stop_condition]")
{
    static constexpr size_t max_gen = 10;

    RCGA ga(10, algorithm::NSGA2{});

    SECTION("reachable threshold")
    {
        ga.stop_condition(stopping::FitnessValue({ 0.0, -1.0 }));
        ga.solve(Tradeoff{}, Bounds{ 0.0, 1.0 }, max_gen);

        REQUIRE(ga.generation_cntr() == 0);
    }

    SECTION("unreachable threshold")
    {
        ga.stop_condition(stopping::FitnessValue({ 0.5, 0.5 }));
        ga.solve(Tradeoff{}, Bounds{ 0.0, 1.0 }, max_gen);

        REQUIRE(ga.generation_cntr() == max_gen - 1);
    }
}

TEST_CASE("composite_stop_condition", "[stop_condition]")
{
    BinaryGA ga(10);

    ga.stop_condition(FitnessBestStall{ 2 } && (!FitnessEvals{ 30 } || FitnessMeanStall{ 3 }));
    ga.solve(DummyFitnessFunction<BinaryGene>(10, 1, DummyFitnessFunction<BinaryGene>::Type::Dynamic), 10);

    REQUIRE(ga.generation_cntr() == 4);
}
