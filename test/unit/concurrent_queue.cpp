/* Copyright (c) 2026 Krisztián Rugási. Subject to the MIT License. */

#include <catch2/catch_test_macros.hpp>
#include "utility/concurrent_queue.hpp"
#include <utility>

using gapp::detail::concurrent_queue;


TEST_CASE("move_assignment", "[concurrent_queue]")
{
    concurrent_queue<int> queue1;
    concurrent_queue<int> queue2;

    REQUIRE(queue2.emplace(1));
    REQUIRE(queue2.emplace(2));

    SECTION("move assignment")
    {
        concurrent_queue<int>& queue = (queue1 = std::move(queue2));

        REQUIRE(&queue == &queue1);
        REQUIRE(queue1.take() == 1);
        REQUIRE(queue1.take() == 2);
        REQUIRE(queue1.empty());
    }

    SECTION("self assignment")
    {
        concurrent_queue<int>& self = queue2;
        concurrent_queue<int>& result = (queue2 = std::move(self));

        REQUIRE(&result == &queue2);
        REQUIRE(queue2.take() == 1);
        REQUIRE(queue2.take() == 2);
        REQUIRE(queue2.empty());
    }
}
