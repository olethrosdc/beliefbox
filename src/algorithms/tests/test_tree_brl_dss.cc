/* -*- Mode: C++; -*- */
// copyright (c) 2017-2026 by Christos Dimitrakakis <christos.dimitrakakis@gmail.com>
/***************************************************************************
 *                                                                         *
 *   This program is free software; you can redistribute it and/or modify  *
 *   it under the terms of the GNU General Public License as published by  *
 *   the Free Software Foundation; either version 2 of the License, or     *
 *   (at your option) any later version.                                   *
 *                                                                         *
 ***************************************************************************/

#include "MersenneTwister.h"
#include "DiscreteMDPCounts.h"
#include "TreeBRL.h"
#include "DSS.h"
#include "DiscreteChain.h"

#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <memory>
#include <vector>

struct EvalResult {
    real value;
    double elapsed_ms;
};

static EvalResult EvalTreeBRL(int n_states,
                              int n_actions,
                              real gamma,
                              MDPModel& belief,
                              RandomNumberGenerator* rng,
                              int start_state,
                              int horizon,
                              int state_samples,
                              int policy_samples,
                              int reward_samples,
                              TreeBRL::LeafNodeValue mode)
{
    TreeBRL tree(n_states, n_actions, gamma, &belief, rng,
                 horizon, state_samples, policy_samples, reward_samples, mode);
    tree.Reset(start_state);

    auto t0 = std::chrono::steady_clock::now();
    real v = (state_samples >= n_states)
                 ? tree.CalculateBeliefTree().CalculateValues()
                 : tree.CalculateSparseBeliefTree().CalculateValues();
    auto t1 = std::chrono::steady_clock::now();

    double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return {v, ms};
}

static EvalResult EvalDSS(int n_states,
                          int n_actions,
                          real gamma,
                          MDPModel& belief,
                          RandomNumberGenerator* rng,
                          int start_state,
                          int horizon,
                          int k_steps,
                          int n_policies,
                          int n_rollouts,
                          int leaf_samples,
                          DSS::LeafNodeValue mode)
{
    DSS dss(n_states, n_actions, gamma, &belief, rng,
            horizon, k_steps, n_policies, n_rollouts, leaf_samples, mode);
    dss.Reset(start_state);

    auto t0 = std::chrono::steady_clock::now();
    real v = dss.EvaluateRootValue();
    auto t1 = std::chrono::steady_clock::now();

    double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return {v, ms};
}

static void PrintRow(const char* label,
                     EvalResult r_min,
                     EvalResult r_lts,
                     EvalResult r_mean,
                     EvalResult r_uts,
                     EvalResult r_max)
{
    double total_ms = r_min.elapsed_ms + r_lts.elapsed_ms +
                      r_mean.elapsed_ms + r_uts.elapsed_ms + r_max.elapsed_ms;
    printf("%-28s | %7.4f %7.4f %7.4f %7.4f %7.4f | %8.2f ms (UTS: %6.2f ms)\n",
           label,
           r_min.value, r_lts.value, r_mean.value, r_uts.value, r_max.value,
           total_ms, r_uts.elapsed_ms);
    fflush(stdout);
}

static void CheckBoundsOrdering(real v_lts, real v_mean, real v_uts, real tol)
{
    assert(v_lts <= v_uts + tol);
    assert(v_mean <= v_uts + tol);
}

template <typename Algo>
static void RunOnlineBenchmark(const char* label,
                               DiscreteEnvironment& env,
                               Algo& algo,
                               int n_steps)
{
    env.Reset();
    algo.Reset(env.getState());
    real total_reward = 0.0;

    auto t0 = std::chrono::steady_clock::now();
    for (int t = 0; t < n_steps; ++t) {
        int state = env.getState();
        real reward = env.getReward();
        int action = algo.Act(reward, state);
        bool ok = env.Act(action);
        total_reward += reward;
        if (!ok) {
            algo.Act(env.getReward(), env.getState());
            env.Reset();
            algo.Reset(env.getState());
        }
    }
    auto t1 = std::chrono::steady_clock::now();

    double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    printf("%-28s | steps=%4d | return=%8.2f | total=%8.2f ms (%6.3f ms/step)\n",
           label, n_steps, total_reward, ms, ms / (double) n_steps);
    fflush(stdout);
}

int main(int argc, char** argv)
{
    int n_states = 10;
    real gamma = 0.99;
    int leaf_samples = 16;
    int online_steps = 100;

    if (argc > 1) n_states = atoi(argv[1]);
    if (argc > 2) gamma = atof(argv[2]);
    if (argc > 3) leaf_samples = atoi(argv[3]);
    if (argc > 4) online_steps = atoi(argv[4]);

    MersenneTwisterRNG rng;
    rng.manualSeed(12345);

    DiscreteChain env(n_states);
    const int n_actions = env.getNActions();
    const real tol = 0.25;
    const real dirichlet_mass = 0.5;

    // Note: Do not call setFixedRewards() here because DiscreteMDPCounts::Clone()
    // unconditionally casts ER[i] to NormalUnknownMeanPrecision*.
    DiscreteMDPCounts prior_belief(n_states, n_actions, dirichlet_mass,
                                   DiscreteMDPCounts::NORMAL);

    printf("\n=== 1. Prior Value Bounds & Runtime Comparison (DiscreteChain, S=%d, gamma=%.2f) ===\n",
           n_states, gamma);
    printf("%-28s | %7s %7s %7s %7s %7s | %s\n",
           "Algorithm (config)", "V_MIN", "V_LTS", "V_MEAN", "V_UTS", "V_MAX", "Runtime");
    printf("---------------------------------------------------------------------------------------------------\n");
    fflush(stdout);

    // Effective lookahead = 1
    {
        auto b_min  = EvalTreeBRL(n_states, n_actions, gamma, prior_belief, &rng, 0, 1, n_states, leaf_samples, 1, TreeBRL::V_MIN);
        auto b_lts  = EvalTreeBRL(n_states, n_actions, gamma, prior_belief, &rng, 0, 1, n_states, leaf_samples, 1, TreeBRL::V_LTS);
        auto b_mean = EvalTreeBRL(n_states, n_actions, gamma, prior_belief, &rng, 0, 1, n_states, leaf_samples, 1, TreeBRL::V_MEAN);
        auto b_uts  = EvalTreeBRL(n_states, n_actions, gamma, prior_belief, &rng, 0, 1, n_states, leaf_samples, 1, TreeBRL::V_UTS);
        auto b_max  = EvalTreeBRL(n_states, n_actions, gamma, prior_belief, &rng, 0, 1, n_states, leaf_samples, 1, TreeBRL::V_MAX);
        PrintRow("TreeBRL Full (H=1)", b_min, b_lts, b_mean, b_uts, b_max);
        CheckBoundsOrdering(b_lts.value, b_mean.value, b_uts.value, tol);

        auto d_min  = EvalDSS(n_states, n_actions, gamma, prior_belief, &rng, 0, 1, 1, 4, 4, leaf_samples, DSS::V_MIN);
        auto d_lts  = EvalDSS(n_states, n_actions, gamma, prior_belief, &rng, 0, 1, 1, 4, 4, leaf_samples, DSS::V_LTS);
        auto d_mean = EvalDSS(n_states, n_actions, gamma, prior_belief, &rng, 0, 1, 1, 4, 4, leaf_samples, DSS::V_MEAN);
        auto d_uts  = EvalDSS(n_states, n_actions, gamma, prior_belief, &rng, 0, 1, 1, 4, 4, leaf_samples, DSS::V_UTS);
        auto d_max  = EvalDSS(n_states, n_actions, gamma, prior_belief, &rng, 0, 1, 1, 4, 4, leaf_samples, DSS::V_MAX);
        PrintRow("DSS (H=1, K=1, N=4, M=4)", d_min, d_lts, d_mean, d_uts, d_max);
        CheckBoundsOrdering(d_lts.value, d_mean.value, d_uts.value, tol);
    }

    // Effective lookahead = 2
    {
        auto b_min  = EvalTreeBRL(n_states, n_actions, gamma, prior_belief, &rng, 0, 2, n_states, leaf_samples, 1, TreeBRL::V_MIN);
        auto b_lts  = EvalTreeBRL(n_states, n_actions, gamma, prior_belief, &rng, 0, 2, n_states, leaf_samples, 1, TreeBRL::V_LTS);
        auto b_mean = EvalTreeBRL(n_states, n_actions, gamma, prior_belief, &rng, 0, 2, n_states, leaf_samples, 1, TreeBRL::V_MEAN);
        auto b_uts  = EvalTreeBRL(n_states, n_actions, gamma, prior_belief, &rng, 0, 2, n_states, leaf_samples, 1, TreeBRL::V_UTS);
        auto b_max  = EvalTreeBRL(n_states, n_actions, gamma, prior_belief, &rng, 0, 2, n_states, leaf_samples, 1, TreeBRL::V_MAX);
        PrintRow("TreeBRL Full (H=2)", b_min, b_lts, b_mean, b_uts, b_max);
        CheckBoundsOrdering(b_lts.value, b_mean.value, b_uts.value, tol);

        int sparse_s = (n_states > 3) ? 3 : n_states - 1;
        auto s_min  = EvalTreeBRL(n_states, n_actions, gamma, prior_belief, &rng, 0, 2, sparse_s, leaf_samples, 1, TreeBRL::V_MIN);
        auto s_lts  = EvalTreeBRL(n_states, n_actions, gamma, prior_belief, &rng, 0, 2, sparse_s, leaf_samples, 1, TreeBRL::V_LTS);
        auto s_mean = EvalTreeBRL(n_states, n_actions, gamma, prior_belief, &rng, 0, 2, sparse_s, leaf_samples, 1, TreeBRL::V_MEAN);
        auto s_uts  = EvalTreeBRL(n_states, n_actions, gamma, prior_belief, &rng, 0, 2, sparse_s, leaf_samples, 1, TreeBRL::V_UTS);
        auto s_max  = EvalTreeBRL(n_states, n_actions, gamma, prior_belief, &rng, 0, 2, sparse_s, leaf_samples, 1, TreeBRL::V_MAX);
        PrintRow("TreeBRL Sparse (H=2, S=3)", s_min, s_lts, s_mean, s_uts, s_max);
        CheckBoundsOrdering(s_lts.value, s_mean.value, s_uts.value, tol);

        auto d_min  = EvalDSS(n_states, n_actions, gamma, prior_belief, &rng, 0, 1, 2, 4, 4, leaf_samples, DSS::V_MIN);
        auto d_lts  = EvalDSS(n_states, n_actions, gamma, prior_belief, &rng, 0, 1, 2, 4, 4, leaf_samples, DSS::V_LTS);
        auto d_mean = EvalDSS(n_states, n_actions, gamma, prior_belief, &rng, 0, 1, 2, 4, 4, leaf_samples, DSS::V_MEAN);
        auto d_uts  = EvalDSS(n_states, n_actions, gamma, prior_belief, &rng, 0, 1, 2, 4, 4, leaf_samples, DSS::V_UTS);
        auto d_max  = EvalDSS(n_states, n_actions, gamma, prior_belief, &rng, 0, 1, 2, 4, 4, leaf_samples, DSS::V_MAX);
        PrintRow("DSS (H=1, K=2, N=4, M=4)", d_min, d_lts, d_mean, d_uts, d_max);
        CheckBoundsOrdering(d_lts.value, d_mean.value, d_uts.value, tol);
    }

    // Effective lookahead = 3 / 4
    {
        auto b_min  = EvalTreeBRL(n_states, n_actions, gamma, prior_belief, &rng, 0, 3, n_states, leaf_samples, 1, TreeBRL::V_MIN);
        auto b_lts  = EvalTreeBRL(n_states, n_actions, gamma, prior_belief, &rng, 0, 3, n_states, leaf_samples, 1, TreeBRL::V_LTS);
        auto b_mean = EvalTreeBRL(n_states, n_actions, gamma, prior_belief, &rng, 0, 3, n_states, leaf_samples, 1, TreeBRL::V_MEAN);
        auto b_uts  = EvalTreeBRL(n_states, n_actions, gamma, prior_belief, &rng, 0, 3, n_states, leaf_samples, 1, TreeBRL::V_UTS);
        auto b_max  = EvalTreeBRL(n_states, n_actions, gamma, prior_belief, &rng, 0, 3, n_states, leaf_samples, 1, TreeBRL::V_MAX);
        PrintRow("TreeBRL Full (H=3)", b_min, b_lts, b_mean, b_uts, b_max);
        CheckBoundsOrdering(b_lts.value, b_mean.value, b_uts.value, tol);

        int sparse_s = (n_states > 3) ? 3 : n_states - 1;
        auto s_min  = EvalTreeBRL(n_states, n_actions, gamma, prior_belief, &rng, 0, 4, sparse_s, leaf_samples, 1, TreeBRL::V_MIN);
        auto s_lts  = EvalTreeBRL(n_states, n_actions, gamma, prior_belief, &rng, 0, 4, sparse_s, leaf_samples, 1, TreeBRL::V_LTS);
        auto s_mean = EvalTreeBRL(n_states, n_actions, gamma, prior_belief, &rng, 0, 4, sparse_s, leaf_samples, 1, TreeBRL::V_MEAN);
        auto s_uts  = EvalTreeBRL(n_states, n_actions, gamma, prior_belief, &rng, 0, 4, sparse_s, leaf_samples, 1, TreeBRL::V_UTS);
        auto s_max  = EvalTreeBRL(n_states, n_actions, gamma, prior_belief, &rng, 0, 4, sparse_s, leaf_samples, 1, TreeBRL::V_MAX);
        PrintRow("TreeBRL Sparse (H=4, S=3)", s_min, s_lts, s_mean, s_uts, s_max);
        CheckBoundsOrdering(s_lts.value, s_mean.value, s_uts.value, tol);

        auto d2_min  = EvalDSS(n_states, n_actions, gamma, prior_belief, &rng, 0, 2, 2, 4, 2, leaf_samples, DSS::V_MIN);
        auto d2_lts  = EvalDSS(n_states, n_actions, gamma, prior_belief, &rng, 0, 2, 2, 4, 2, leaf_samples, DSS::V_LTS);
        auto d2_mean = EvalDSS(n_states, n_actions, gamma, prior_belief, &rng, 0, 2, 2, 4, 2, leaf_samples, DSS::V_MEAN);
        auto d2_uts  = EvalDSS(n_states, n_actions, gamma, prior_belief, &rng, 0, 2, 2, 4, 2, leaf_samples, DSS::V_UTS);
        auto d2_max  = EvalDSS(n_states, n_actions, gamma, prior_belief, &rng, 0, 2, 2, 4, 2, leaf_samples, DSS::V_MAX);
        PrintRow("DSS (H=2, K=2, N=4, M=2)", d2_min, d2_lts, d2_mean, d2_uts, d2_max);
        CheckBoundsOrdering(d2_lts.value, d2_mean.value, d2_uts.value, tol);

        auto d1_min  = EvalDSS(n_states, n_actions, gamma, prior_belief, &rng, 0, 1, 4, 4, 4, leaf_samples, DSS::V_MIN);
        auto d1_lts  = EvalDSS(n_states, n_actions, gamma, prior_belief, &rng, 0, 1, 4, 4, 4, leaf_samples, DSS::V_LTS);
        auto d1_mean = EvalDSS(n_states, n_actions, gamma, prior_belief, &rng, 0, 1, 4, 4, 4, leaf_samples, DSS::V_MEAN);
        auto d1_uts  = EvalDSS(n_states, n_actions, gamma, prior_belief, &rng, 0, 1, 4, 4, 4, leaf_samples, DSS::V_UTS);
        auto d1_max  = EvalDSS(n_states, n_actions, gamma, prior_belief, &rng, 0, 1, 4, 4, 4, leaf_samples, DSS::V_MAX);
        PrintRow("DSS (H=1, K=4, N=4, M=4)", d1_min, d1_lts, d1_mean, d1_uts, d1_max);
        CheckBoundsOrdering(d1_lts.value, d1_mean.value, d1_uts.value, tol);
    }

    // 2. Posterior concentration check
    DiscreteMDPCounts post_belief(n_states, n_actions, dirichlet_mass,
                                  DiscreteMDPCounts::NORMAL);
    for (int ep = 0; ep < 200; ++ep) {
        env.Reset();
        for (int t = 0; t < 20; ++t) {
            int s = env.getState();
            int a = (ep + t) % n_actions;
            env.Act(a);
            post_belief.AddTransition(s, a, env.getReward(), env.getState());
        }
    }

    printf("\n=== 2. Posterior Concentration (after 4000 transitions, H_eff=2) ===\n");
    printf("%-28s | %7s %7s %7s | spread (UTS - LTS)\n",
           "Algorithm (config)", "V_LTS", "V_MEAN", "V_UTS");
    printf("------------------------------------------------------------------------\n");
    fflush(stdout);
    {
        auto b_lts  = EvalTreeBRL(n_states, n_actions, gamma, post_belief, &rng, 0, 2, n_states, leaf_samples, 1, TreeBRL::V_LTS);
        auto b_mean = EvalTreeBRL(n_states, n_actions, gamma, post_belief, &rng, 0, 2, n_states, leaf_samples, 1, TreeBRL::V_MEAN);
        auto b_uts  = EvalTreeBRL(n_states, n_actions, gamma, post_belief, &rng, 0, 2, n_states, leaf_samples, 1, TreeBRL::V_UTS);
        printf("%-28s | %7.4f %7.4f %7.4f | %7.4f\n",
               "TreeBRL Full (H=2)", b_lts.value, b_mean.value, b_uts.value,
               b_uts.value - b_lts.value);
        fflush(stdout);
        assert(std::fabs(b_uts.value - b_lts.value) < tol);

        auto d_lts  = EvalDSS(n_states, n_actions, gamma, post_belief, &rng, 0, 1, 2, 4, 4, leaf_samples, DSS::V_LTS);
        auto d_mean = EvalDSS(n_states, n_actions, gamma, post_belief, &rng, 0, 1, 2, 4, 4, leaf_samples, DSS::V_MEAN);
        auto d_uts  = EvalDSS(n_states, n_actions, gamma, post_belief, &rng, 0, 1, 2, 4, 4, leaf_samples, DSS::V_UTS);
        printf("%-28s | %7.4f %7.4f %7.4f | %7.4f\n",
               "DSS (H=1, K=2, N=4, M=4)", d_lts.value, d_mean.value, d_uts.value,
               d_uts.value - d_lts.value);
        fflush(stdout);
        assert(std::fabs(d_uts.value - d_lts.value) < tol);
    }

    // 3. Online Act() runtime and cumulative reward comparison
    printf("\n=== 3. Online Act() Runtime & Return Comparison (V_UTS leaves) ===\n");
    fflush(stdout);
    {
        DiscreteMDPCounts b1(n_states, n_actions, dirichlet_mass,
                             DiscreteMDPCounts::NORMAL);
        TreeBRL tree_full(n_states, n_actions, gamma, &b1, &rng,
                          3, n_states, 4, 1, TreeBRL::V_UTS);
        RunOnlineBenchmark("TreeBRL Full (H=3)", env, tree_full, online_steps);

        DiscreteMDPCounts b2(n_states, n_actions, dirichlet_mass,
                             DiscreteMDPCounts::NORMAL);
        int sparse_s = (n_states > 3) ? 3 : n_states - 1;
        TreeBRL tree_sparse(n_states, n_actions, gamma, &b2, &rng,
                            4, sparse_s, 4, 1, TreeBRL::V_UTS);
        RunOnlineBenchmark("TreeBRL Sparse (H=4, S=3)", env, tree_sparse, online_steps);

        DiscreteMDPCounts b3(n_states, n_actions, dirichlet_mass,
                             DiscreteMDPCounts::NORMAL);
        DSS dss_h2k2(n_states, n_actions, gamma, &b3, &rng,
                     2, 2, 4, 2, 4, DSS::V_UTS);
        RunOnlineBenchmark("DSS (H=2, K=2, N=4, M=2)", env, dss_h2k2, online_steps);

        DiscreteMDPCounts b4(n_states, n_actions, dirichlet_mass,
                             DiscreteMDPCounts::NORMAL);
        DSS dss_h1k4(n_states, n_actions, gamma, &b4, &rng,
                     1, 4, 4, 4, 4, DSS::V_UTS);
        RunOnlineBenchmark("DSS (H=1, K=4, N=4, M=4)", env, dss_h1k4, online_steps);
    }

    printf("\nAll assertions passed.\n");
    return 0;
}
