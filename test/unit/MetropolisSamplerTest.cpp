#include <catch2/catch_all.hpp>
#include <MetropolisSampler.h>
#include <Rand.h>
#include <limits>
#include <stdexcept>
#include <vector>

TEST_CASE("Metropolis Gaussian widths can be replaced", "[MetropolisSampler]")
{
    MetropolisSampler sampler;
    const ParameterDict original = {{"x", 0.1}, {"y", 0.2}};
    sampler.SetSigmas(original);
    REQUIRE(sampler.GetSigmas() == original);
    const ParameterDict replacement = {{"x", 0}};
    sampler.SetSigmas(replacement);
    REQUIRE(sampler.GetSigmas() == replacement);
    REQUIRE(sampler.Draw({{"x", 2}}) == ParameterDict{{"x", 2}});
}

TEST_CASE("Metropolis Gaussian proposals have the configured moments", "[MetropolisSampler]")
{
    Rand::SetSeed(12345);
    MetropolisSampler sampler;
    sampler.SetSigmas({{"x", 0.4}, {"y", 1.2}});
    const ParameterDict current = {{"x", 2}, {"y", -3}};
    double sumX = 0, sumY = 0, sumXX = 0, sumYY = 0, sumXY = 0;
    const int draws = 20000;
    for (int i = 0; i < draws; ++i)
    {
        const ParameterDict proposal = sampler.Draw(current);
        REQUIRE(proposal.size() == current.size());
        // Standardised increments should have mean zero, variance one, and no covariance.
        const double x = (proposal.at("x") - 2) / 0.4;
        const double y = (proposal.at("y") + 3) / 1.2;
        sumX += x;
        sumY += y;
        sumXX += x * x;
        sumYY += y * y;
        sumXY += x * y;
    }
    // Loose tolerances relative to sampling error, with a reproducible nonzero seed.
    REQUIRE(sumX / draws == Catch::Approx(0).margin(0.05));
    REQUIRE(sumY / draws == Catch::Approx(0).margin(0.05));
    REQUIRE(sumXX / draws == Catch::Approx(1).margin(0.08));
    REQUIRE(sumYY / draws == Catch::Approx(1).margin(0.08));
    REQUIRE(sumXY / draws == Catch::Approx(0).margin(0.05));
    REQUIRE(current == ParameterDict{{"x", 2}, {"y", -3}});
    REQUIRE(sampler.CorrectAccParam() == 0);
}

TEST_CASE("Fixed Gaussian parameters stay fixed and can be released", "[MetropolisSampler]")
{
    Rand::SetSeed(23456);
    MetropolisSampler sampler;
    sampler.SetSigmas({{"moving", 0.2}});
    sampler.Fix("fixed");
    const ParameterDict current = {{"fixed", 2}, {"moving", 3}};
    for (int i = 0; i < 10; ++i)
    {
        const ParameterDict proposal = sampler.Draw(current);
        REQUIRE(proposal.at("fixed") == 2);
        REQUIRE(proposal.at("moving") != 3);
    }
    sampler.SetSigmas({{"fixed", 0.1}, {"moving", 0.2}});
    sampler.Release("fixed");
    REQUIRE(sampler.Draw(current).at("fixed") != 2);
}

TEST_CASE("Metropolis reflection changes only its coordinate and reverses itself", "[MetropolisSampler]")
{
    MetropolisSampler sampler;
    sampler.SetSigmas({{"theta", 0.1}, {"nuisance", 0.2}});
    sampler.SetReflection("theta", 0.5, 1);
    const ParameterDict current = {{"theta", 0.307}, {"nuisance", 2}};
    const ParameterDict proposal = sampler.Draw(current);
    REQUIRE(proposal.size() == current.size());
    REQUIRE(proposal.at("theta") == Catch::Approx(0.693));
    REQUIRE(proposal.at("nuisance") == 2);
    REQUIRE(sampler.Draw(proposal).at("theta") == Catch::Approx(current.at("theta")));
    REQUIRE(current.at("theta") == 0.307);
    REQUIRE(sampler.CorrectAccParam() == 0);
}

TEST_CASE("Active Metropolis reflections conflict with fixed parameters", "[MetropolisSampler]")
{
    MetropolisSampler sampler;
    sampler.SetSigmas({{"theta", 0}});
    const ParameterDict current = {{"theta", 0.307}};
    SECTION("Fix then reflect")
    {
        sampler.Fix("theta");
        REQUIRE_THROWS_AS(sampler.SetReflection("theta", 0.5, 1), std::invalid_argument);
        REQUIRE_THROWS_WITH(sampler.SetReflection("theta", 0.5, 1),
                            Catch::Matchers::ContainsSubstring("theta"));
        REQUIRE(sampler.Draw(current) == current);
        REQUIRE_NOTHROW(sampler.SetReflection("theta", 0.5, 0));
        sampler.Release("theta");
        sampler.SetReflection("theta", 0.5, 1);
        REQUIRE(sampler.Draw(current).at("theta") == Catch::Approx(0.693));
    }
    SECTION("Reflect then fix")
    {
        sampler.SetReflection("theta", 0.5, 1);
        REQUIRE_THROWS_AS(sampler.Fix("theta"), std::invalid_argument);
        REQUIRE_THROWS_WITH(sampler.Fix("theta"), Catch::Matchers::ContainsSubstring("theta"));
        REQUIRE(sampler.Draw(current).at("theta") == Catch::Approx(0.693));
        sampler.SetReflection("theta", 0.5, 0);
        REQUIRE_NOTHROW(sampler.Fix("theta"));
        REQUIRE(sampler.Draw(current) == current);
    }
}

TEST_CASE("Metropolis reflections share probability with Gaussian proposals", "[MetropolisSampler]")
{
    Rand::SetSeed(34567);
    MetropolisSampler sampler;
    sampler.SetSigmas({{"x", 0.1}, {"y", 0.2}, {"nuisance", 0.3}});
    sampler.Fix("fixed");
    sampler.SetReflection("x", 0.5, 0.1);
    sampler.SetReflection("y", 2, 0.25);
    const ParameterDict current = {{"x", 0.2}, {"y", 1}, {"nuisance", 7}, {"fixed", 9}};
    int reflectedX = 0, reflectedY = 0, gaussian = 0;
    const int draws = 10000;
    for (int i = 0; i < draws; ++i)
    {
        const ParameterDict proposal = sampler.Draw(current);
        REQUIRE(proposal.size() == current.size());
        REQUIRE(proposal.at("fixed") == 9);
        if (proposal.at("nuisance") != 7)
        {
            ++gaussian;
            REQUIRE(proposal.at("x") != current.at("x"));
            REQUIRE(proposal.at("y") != current.at("y"));
        }
        else if (proposal.at("x") == Catch::Approx(0.8))
        {
            ++reflectedX;
            REQUIRE(proposal.at("y") == 1);
        }
        else
        {
            ++reflectedY;
            REQUIRE(proposal.at("x") == 0.2);
            REQUIRE(proposal.at("y") == 3);
        }
    }
    // A 0.03 absolute tolerance is over six standard errors for each frequency.
    REQUIRE(double(reflectedX) / draws == Catch::Approx(0.1).margin(0.03));
    REQUIRE(double(reflectedY) / draws == Catch::Approx(0.25).margin(0.03));
    REQUIRE(double(gaussian) / draws == Catch::Approx(0.65).margin(0.03));
}

TEST_CASE("Metropolis reflection settings are validated", "[MetropolisSampler]")
{
    MetropolisSampler sampler;
    const double infinity = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (double probability : {-0.1, 1.1, infinity, -infinity, nan})
        REQUIRE_THROWS_AS(sampler.SetReflection("x", 0.5, probability), std::invalid_argument);
    for (double centre : {infinity, -infinity, nan})
        REQUIRE_THROWS_AS(sampler.SetReflection("x", centre, 0.2), std::invalid_argument);
    sampler.SetReflection("x", 0.5, 0.6);
    REQUIRE_THROWS_AS(sampler.SetReflection("y", 0, 0.5), std::invalid_argument);
    // Failed addition must not leave a y reflection behind or consume its probability budget.
    REQUIRE_NOTHROW(sampler.SetReflection("x", 0.5, 1));
    REQUIRE_NOTHROW(sampler.Draw({{"x", 0.2}}));
}

TEST_CASE("Metropolis reflection replacement preserves valid configuration on failure", "[MetropolisSampler]")
{
    MetropolisSampler sampler;
    const ParameterDict current = {{"x", 0.2}};
    sampler.SetReflection("x", 0.5, 1);
    REQUIRE_THROWS_AS(sampler.SetReflection("x", 2, 1.1), std::invalid_argument);
    REQUIRE(sampler.Draw(current).at("x") == Catch::Approx(0.8));
    sampler.SetReflection("x", 2, 1);
    REQUIRE(sampler.Draw(current).at("x") == Catch::Approx(3.8));
    // Replacing x must exclude its old probability from the total.
    sampler.SetReflection("x", 2, 0.4);
    sampler.SetReflection("y", 1, 0.6);
    REQUIRE_THROWS_AS(sampler.SetReflection("x", 0, 0.5), std::invalid_argument);
    sampler.SetReflection("y", 1, 0);
    REQUIRE_NOTHROW(sampler.SetReflection("x", 2, 1));
}

TEST_CASE("Unknown reflection names fail before selection or random draws", "[MetropolisSampler]")
{
    MetropolisSampler sampler;
    sampler.SetSigmas({{"x", 0.1}});
    sampler.SetReflection("x", 0.5, 0.2);
    sampler.SetReflection("typo", 0.5, 1e-12);
    Rand::SetSeed(45678);
    const double expectedUniform = Rand::Uniform();
    Rand::SetSeed(45678);
    REQUIRE_THROWS_AS(sampler.Draw({{"x", 0.2}}), std::invalid_argument);
    REQUIRE_THROWS_WITH(sampler.Draw({{"x", 0.2}}),
                        Catch::Matchers::ContainsSubstring("typo"));
    REQUIRE(Rand::Uniform() == expectedUniform);
    sampler.SetReflection("typo", 0.5, 0);
    REQUIRE_NOTHROW(sampler.Draw({{"x", 0.2}}));
}

TEST_CASE("Disabled Metropolis reflections preserve the Gaussian random sequence", "[MetropolisSampler]")
{
    MetropolisSampler baseline;
    const ParameterDict sigmas = {{"x", 0.1}, {"y", 0.2}};
    const ParameterDict current = {{"x", 0.2}, {"y", 3}};
    baseline.SetSigmas(sigmas);
    Rand::SetSeed(56789);
    std::vector<ParameterDict> expected;
    for (int i = 0; i < 10; ++i)
        expected.push_back(baseline.Draw(current));
    REQUIRE(expected.front().at("x") != current.at("x"));
    MetropolisSampler sampler;
    sampler.SetSigmas(sigmas);
    SECTION("Initially zero probability")
    {
        sampler.SetReflection("x", 0.5, 0);
    }
    SECTION("Previously active reflection disabled")
    {
        sampler.SetReflection("x", 0.5, 0.8);
        sampler.SetReflection("x", 0.5, 0);
    }
    Rand::SetSeed(56789);
    for (const ParameterDict &proposal : expected)
        REQUIRE(sampler.Draw(current) == proposal);
}
