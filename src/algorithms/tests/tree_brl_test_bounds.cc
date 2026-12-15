/* -*- Mode: C++; -*- */
#include "MersenneTwister.h"
#include "DiscreteMDPCounts.h"
#include "TreeBRL.h"
#include "DiscreteChain.h"

#include <cassert>
#include <cmath>
#include <cstdio>
#include <memory>

static real EvalRoot(int n_states,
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
    if (state_samples >= n_states) {
        return tree.CalculateBeliefTree().CalculateValues();
    }
    return tree.CalculateSparseBeliefTree().CalculateValues();
}

int main()
{
    MersenneTwisterRNG rng;
    rng.manualSeed(12345);

    DiscreteChain env(5);
    const int n_states = env.getNStates();
    const int n_actions = env.getNActions();
    const real gamma = 0.9;
    const int policy_samples = 64;
    const int reward_samples = 2;
    const real tol = 0.05;

    DiscreteMDPCounts belief(n_states, n_actions, 0.5, DiscreteMDPCounts::NORMAL);

    // 1. Bound ordering under prior uncertainty (full expansion, horizon = 1)
    real v_min  = EvalRoot(n_states, n_actions, gamma, belief, &rng, 0, 1, n_states, policy_samples, reward_samples, TreeBRL::V_MIN);
    real v_lts  = EvalRoot(n_states, n_actions, gamma, belief, &rng, 0, 1, n_states, policy_samples, reward_samples, TreeBRL::V_LTS);
    real v_mean = EvalRoot(n_states, n_actions, gamma, belief, &rng, 0, 1, n_states, policy_samples, reward_samples, TreeBRL::V_MEAN);
    real v_uts  = EvalRoot(n_states, n_actions, gamma, belief, &rng, 0, 1, n_states, policy_samples, reward_samples, TreeBRL::V_UTS);
    real v_max  = EvalRoot(n_states, n_actions, gamma, belief, &rng, 0, 1, n_states, policy_samples, reward_samples, TreeBRL::V_MAX);

    printf("Prior H=1: V_MIN=%.4f V_LTS=%.4f V_MEAN=%.4f V_UTS=%.4f V_MAX=%.4f\n",
           v_min, v_lts, v_mean, v_uts, v_max);

    assert(v_min <= v_lts + tol);
    assert(v_lts <= v_uts + tol);
    assert(v_mean <= v_uts + tol);
    assert(v_uts <= v_max + tol);

    // 2. Sparse vs. full tree consistency (catches reward_samples scaling error)
    real v_full   = EvalRoot(n_states, n_actions, gamma, belief, &rng, 0, 2, n_states,     policy_samples, reward_samples, TreeBRL::V_UTS);
    real v_sparse = EvalRoot(n_states, n_actions, gamma, belief, &rng, 0, 2, n_states - 1, policy_samples, reward_samples, TreeBRL::V_UTS);
    printf("H=2 Full vs Sparse: full=%.4f sparse=%.4f\n", v_full, v_sparse);
    assert(std::fabs(v_full - v_sparse) < 0.25 * std::fabs(v_full) + tol);

    // 3. Posterior concentration: observing transitions must shrink (V_UTS - V_LTS) and update V_MEAN
    real prior_spread = v_uts - v_lts;
    for (int ep = 0; ep < 200; ++ep) {
        env.Reset();
        for (int t = 0; t < 20; ++t) {
            int s = env.getState();
            int a = (ep + t) % n_actions;
            env.Act(a);
            belief.AddTransition(s, a, env.getReward(), env.getState());
        }
    }
    real post_lts  = EvalRoot(n_states, n_actions, gamma, belief, &rng, 0, 1, n_states, policy_samples, reward_samples, TreeBRL::V_LTS);
    real post_mean = EvalRoot(n_states, n_actions, gamma, belief, &rng, 0, 1, n_states, policy_samples, reward_samples, TreeBRL::V_MEAN);
    real post_uts  = EvalRoot(n_states, n_actions, gamma, belief, &rng, 0, 1, n_states, policy_samples, reward_samples, TreeBRL::V_UTS);
    printf("Posterior H=1: V_LTS=%.4f V_MEAN=%.4f V_UTS=%.4f (spread %.4f -> %.4f)\n",
           post_lts, post_mean, post_uts, prior_spread, post_uts - post_lts);

    assert(post_lts <= post_uts + tol);
    assert((post_uts - post_lts) < prior_spread + tol);
    assert(std::fabs(post_mean - v_mean) > 1e-3);

    // 4. Horizon=0 regression check (tree.Qs must not be overwritten with zeros)
    TreeBRL h0_tree(n_states, n_actions, gamma, &belief, &rng,
                    0, n_states, policy_samples, reward_samples, TreeBRL::V_UTS);
    h0_tree.Reset(0);
    real v_h0 = h0_tree.CalculateBeliefTree().CalculateValues();
    printf("H=0 V_UTS=%.4f\n", v_h0);
    assert(v_h0 > 0.0);

    return 0;
}
