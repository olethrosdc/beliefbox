// -*- Mode: c++ -*-
// copyright (c) 2017-2026 by Dyvia Grover and Christos Dimitrakakis <christos.dimitrakakis@gmail.com>
/***************************************************************************
 *                                                                         *
 *   This program is free software; you can redistribute it and/or modify  *
 *   it under the terms of the GNU General Public License as published by  *
 *   the Free Software Foundation; either version 2 of the License, or     *
 *   (at your option) any later version.                                   *
 *                                                                         *
 ***************************************************************************/

#ifndef DSS_H
#define DSS_H

#include "DiscreteMDP.h"
#include "DiscretePolicy.h"
#include "Matrix.h"
#include "MDPModel.h"
#include "OnlineAlgorithm.h"
#include "PolicyEvaluation.h"
#include "RandomNumberGenerator.h"
#include "ValueIteration.h"
#include "real.h"

#include <memory>
#include <vector>

/// \ingroup ReinforcementLearning
/// @{

/** Deep Sparse Sampling (DSS) for Bayesian Reinforcement Learning.

    Implements macro-step policy sampling over H stages of K rollout steps
    each (effective lookahead H * K), following Grover, Basu, & Dimitrakakis
    (AISTATS 2020).
*/
class DSS : public OnlineAlgorithm<int, int>
{
public:
    enum LeafNodeValue {
        NONE = 0x0,
        V_MIN,
        V_MAX,
        V_MEAN,
        V_UTS,
        V_LTS
    };

protected:
    const int n_states;                  ///< number of states
    const int n_actions;                 ///< number of actions
    real gamma;                          ///< discount factor
    int current_state;                   ///< current environment state
    int current_action;                  ///< last action taken
    MDPModel* belief;                    ///< posterior belief over MDPs
    RandomNumberGenerator* rng;          ///< random number generator
    int horizon;                         ///< number of macro-stages (H)
    int k_steps;                         ///< rollout steps per stage (K)
    int n_policies;                      ///< policies sampled per stage (N)
    int n_rollouts;                      ///< rollouts per policy (M)
    int leaf_samples;                    ///< MDP samples for leaf bounds
    LeafNodeValue leaf_node_expansion;   ///< leaf heuristic at depth H
    real vi_threshold;                   ///< value iteration convergence threshold
    int T;                               ///< elapsed decision steps
    int best_root_action;                ///< action selected by best root policy
    Vector Qs;                           ///< cached root action values

    /// Recursive stage evaluation over hyper-state (node_belief, state).
    real EvaluateNode(const MDPModel* node_belief, int state, int depth);

    /// Leaf value estimators at depth == horizon.
    real EvaluateLeaf(const MDPModel* leaf_belief, int state) const;
    real MeanMDPValue(const MDPModel* leaf_belief, int state) const;
    real UTSValue(const MDPModel* leaf_belief, int state) const;
    real LTSValue(const MDPModel* leaf_belief, int state) const;

public:
    DSS(int n_states_,
        int n_actions_,
        real gamma_,
        MDPModel* belief_,
        RandomNumberGenerator* rng_,
        int horizon_ = 2,
        int k_steps_ = 5,
        int n_policies_ = 4,
        int n_rollouts_ = 2,
        int leaf_samples_ = 2,
        LeafNodeValue leaf_node_expansion_ = NONE,
        real vi_threshold_ = 1e-3);

    virtual ~DSS();

    virtual void Reset();
    virtual void Reset(int state);

    /// Full observation update.
    virtual real Observe(const int& state,
                         const int& action,
                         real reward,
                         const int& next_state,
                         const int& next_action);

    /// Partial observation update using internal state/action.
    virtual real Observe(real reward,
                         const int& next_state,
                         const int& next_action);

    /// Update belief with transition, plan via DSS, and return action.
    virtual int Act(real reward, const int& next_state);

    /// Evaluate the root belief tree at current_state without advancing T.
    real EvaluateRootValue();

    /// Set singular reward distributions on the underlying belief.
    virtual void setFixedRewards(const Matrix& rewards)
    {
        belief->setFixedRewards(rewards);
    }

    virtual real getValue(int state, int action)
    {
        if (state == current_state && action >= 0 && action < n_actions) {
            return Qs(action);
        }
        Serror("Value only cached for current_state\n");
        return 0.0;
    }
};

/// @}
#endif
