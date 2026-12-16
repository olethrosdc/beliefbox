// -*- Mode: c++ -*-
// copyright (c) 2017-2026 by Divya Grover and Christos Dimitrakakis <christos.dimitrakakis@gmail.com>
/***************************************************************************
 *                                                                         *
 *   This program is free software; you can redistribute it and/or modify  *
 *   it under the terms of the GNU General Public License as published by  *
 *   the Free Software Foundation; either version 2 of the License, or     *
 *   (at your option) any later version.                                   *
 *                                                                         *
 ***************************************************************************/

#include "DSS.h"

#include <cassert>
#include <cmath>
#include <limits>

#ifdef _OPENMP
#include <omp.h>
#endif

DSS::DSS(int n_states_,
         int n_actions_,
         real gamma_,
         MDPModel* belief_,
         RandomNumberGenerator* rng_,
         int horizon_,
         int k_steps_,
         int n_policies_,
         int n_rollouts_,
         int leaf_samples_,
         LeafNodeValue leaf_node_expansion_,
         real vi_threshold_)
    : n_states(n_states_),
      n_actions(n_actions_),
      gamma(gamma_),
      current_state(-1),
      current_action(-1),
      belief(belief_),
      rng(rng_),
      horizon(horizon_),
      k_steps(k_steps_),
      n_policies(n_policies_),
      n_rollouts(n_rollouts_),
      leaf_samples(leaf_samples_),
      leaf_node_expansion(leaf_node_expansion_),
      vi_threshold(vi_threshold_),
      T(0),
      best_root_action(0),
      Qs(n_actions_)
{
    assert(n_states > 0);
    assert(n_actions > 0);
    assert(gamma >= 0.0 && gamma <= 1.0);
    assert(belief != nullptr);
    assert(rng != nullptr);
    assert(horizon >= 1);
    assert(k_steps >= 1);
    assert(n_policies >= 1);
    assert(n_rollouts >= 1);
    assert(leaf_samples >= 1);
    assert(vi_threshold > 0.0);

    const char* leaf_value_name[] = {"None", "V_Min", "V_Max", "V_mean", "V_U", "V_L"};
    logmsg("Starting DSS with %d states, %d actions, H=%d stages, K=%d steps, N=%d policies, M=%d rollouts, %s bounds\n",
           n_states, n_actions, horizon, k_steps, n_policies, n_rollouts,
           leaf_value_name[leaf_node_expansion]);
}

DSS::~DSS()
{
}

void DSS::Reset()
{
    current_state = -1;
    current_action = -1;
}

void DSS::Reset(int state)
{
    assert(state >= 0 && state < n_states);
    current_state = state;
    current_action = -1;
}

real DSS::Observe(const int& state,
                  const int& action,
                  real reward,
                  const int& next_state,
                  const int& next_action)
{
    if (state >= 0) {
        belief->AddTransition(state, action, reward, next_state);
    }
    current_state = next_state;
    current_action = next_action;
    return 0.0;
}

real DSS::Observe(real reward,
                  const int& next_state,
                  const int& next_action)
{
    if (current_state >= 0 && current_action >= 0) {
        belief->AddTransition(current_state, current_action, reward, next_state);
    }
    current_state = next_state;
    current_action = next_action;
    return 0.0;
}

int DSS::Act(real reward, const int& next_state)
{
    assert(next_state >= 0 && next_state < n_states);

    T++;
    if (current_state >= 0 && current_action >= 0) {
        belief->AddTransition(current_state, current_action, reward, next_state);
    }
    current_state = next_state;

    EvaluateRootValue();
    current_action = best_root_action;
    return current_action;
}

real DSS::EvaluateRootValue()
{
    assert(current_state >= 0 && current_state < n_states);
    return EvaluateNode(belief, current_state, 0);
}

real DSS::EvaluateNode(const MDPModel* node_belief, int state, int depth)
{
    if (depth >= horizon) {
        return EvaluateLeaf(node_belief, state);
    }

    // 1. Sample N posterior MDPs sequentially (rng is stateful) and solve in parallel.
    std::vector<std::unique_ptr<DiscreteMDP>> sampled_mdps(n_policies);
    std::vector<std::unique_ptr<ValueIteration>> solvers(n_policies);
    for (int i = 0; i < n_policies; ++i) {
        sampled_mdps[i].reset(node_belief->generate());
        solvers[i].reset(new ValueIteration(sampled_mdps[i].get(), gamma));
    }

#ifdef _OPENMP
#pragma omp parallel for if (n_policies > 1)
#endif
    for (int i = 0; i < n_policies; ++i) {
        solvers[i]->ComputeStateValuesStandard(vi_threshold);
    }

    const real stage_discount = std::pow(gamma, k_steps);
    Vector policy_values(n_policies);
    std::vector<int> root_actions(n_policies, 0);

    // 2. Evaluate each candidate policy over M posterior-predictive K-step rollouts.
    for (int i = 0; i < n_policies; ++i) {
        FixedDiscretePolicy* policy = solvers[i]->getPolicy();
        real q_pi = 0.0;

        for (int m = 0; m < n_rollouts; ++m) {
            std::unique_ptr<MDPModel> rollout_belief(node_belief->Clone());
            int s = state;
            policy->Reset(s);
            int a = policy->SelectAction();
            if (depth == 0 && m == 0) {
                root_actions[i] = a;
            }

            real stage_return = 0.0;
            real discount = 1.0;

            for (int k = 0; k < k_steps; ++k) {
                int s_next = rollout_belief->GenerateTransition(s, a);
                real r = rollout_belief->GenerateReward(s, a);
                rollout_belief->AddTransition(s, a, r, s_next);

                stage_return += discount * r;
                discount *= gamma;

                s = s_next;
                policy->Observe(r, s);
                a = policy->SelectAction();
            }

            real v_next = EvaluateNode(rollout_belief.get(), s, depth + 1);
            q_pi += stage_return + stage_discount * v_next;
        }

        policy_values(i) = q_pi / (real) n_rollouts;
    }

    int best_idx = ArgMax(policy_values);
    real best_value = policy_values(best_idx);

    if (depth == 0) {
        best_root_action = root_actions[best_idx];
        const real neg_inf = -std::numeric_limits<real>::infinity();
        for (int a = 0; a < n_actions; ++a) {
            Qs(a) = neg_inf;
        }
        for (int i = 0; i < n_policies; ++i) {
            int a = root_actions[i];
            if (policy_values(i) > Qs(a)) {
                Qs(a) = policy_values(i);
            }
        }
    }

    return best_value;
}

real DSS::EvaluateLeaf(const MDPModel* leaf_belief, int state) const
{
    switch (leaf_node_expansion) {
    case NONE:
    case V_MIN:
        return 0.0;
    case V_MAX:
        return (gamma < 1.0) ? (1.0 / (1.0 - gamma)) : 0.0;
    case V_MEAN:
        return MeanMDPValue(leaf_belief, state);
    case V_UTS:
        return UTSValue(leaf_belief, state);
    case V_LTS:
        return LTSValue(leaf_belief, state);
    }
    return 0.0;
}

real DSS::MeanMDPValue(const MDPModel* leaf_belief, int state) const
{
    const DiscreteMDP* mean_model = leaf_belief->getMeanMDP();
    ValueIteration vi(mean_model, gamma);
    vi.ComputeStateValuesStandard(vi_threshold);
    return vi.getValue(state);
}

real DSS::UTSValue(const MDPModel* leaf_belief, int state) const
{
    real v_sum = 0.0;
    for (int i = 0; i < leaf_samples; ++i) {
        std::unique_ptr<DiscreteMDP> sampled_model(leaf_belief->generate());
        ValueIteration vi(sampled_model.get(), gamma);
        vi.ComputeStateValuesStandard(vi_threshold);
        v_sum += vi.getValue(state);
    }
    return v_sum / (real) leaf_samples;
}

real DSS::LTSValue(const MDPModel* leaf_belief, int state) const
{
    const DiscreteMDP* mean_model = leaf_belief->getMeanMDP();
    ValueIteration vi(mean_model, gamma);
    vi.ComputeStateValuesStandard(vi_threshold);
    FixedDiscretePolicy* policy = vi.getPolicy();

    real v_sum = 0.0;
    for (int i = 0; i < leaf_samples; ++i) {
        std::unique_ptr<DiscreteMDP> sampled_model(leaf_belief->generate());
        PolicyEvaluation pe(policy, sampled_model.get(), gamma);
        pe.ComputeStateValues(vi_threshold);
        v_sum += pe.getValue(state);
    }
	delete policy;
    return v_sum / (real) leaf_samples;
}
