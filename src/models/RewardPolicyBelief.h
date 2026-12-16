// -*- Mode: c++ -*-
// copyright (c) 2011 by Christos Dimitrakakis <christos.dimitrakakis@gmail.com>
/***************************************************************************
 *                                                                         *
 *   This program is free software; you can redistribute it and/or modify  *
 *   it under the terms of the GNU General Public License as published by  *
 *   the Free Software Foundation; either version 2 of the License, or     *
 *   (at your option) any later version.                                   *
 *                                                                         *
 ***************************************************************************/

#ifndef REWARD_POLICY_BELIEF_H
#define REWARD_POLICY_BELIEF_H

#include "PolicyBelief.h"
#include "DiscreteMDP.h"

/** A model for inverse reinforcement learning, using a prior on epsilon optimality of policies.

    From the paper

    "Bayesian Multi-task Inverse Reinforcement Learning",
    C. Dimitrakakis, C. Rothkopf, EWRL 2011.

 */
class RewardPolicyBelief
{
protected:
	int n_states; ///< the number of states
	int n_actions; ///< the number of actions
	real lambda; ///< Exponential distribution parameter for the sub-optimality of policies
	real epsilon; ///< accuracy
    DirichletProductPolicyBelief policy_belief;   ///< prior about policies
	real gamma; ///< value of gamma (assumed known here)
	DiscreteMDP mdp; ///< the actual MDP (transitions assumed known here)
	std::vector<DiscreteSpaceRewardDistribution*> rewards; ///< set of reward functions
    int n_policies; ///< number of policy samples required
	std::vector<FixedDiscretePolicy*> policies; ///< storage for sampled policies from the belief
	Vector P_rewards; ///< posterior probability of each reward function
    Vector estimated_reward;
public:
    RewardPolicyBelief(real lambda_,
                       real gamma_,
					   const DiscreteMDP& mdp_,
					   const std::vector<DiscreteSpaceRewardDistribution*> rewards_);	

    RewardPolicyBelief(real lambda_,
                       real gamma_,
					   const DiscreteMDP& mdp_);

    RewardPolicyBelief(real lambda_,
                       real gamma_,
                       const DiscreteMDP& mdp_,
                       const DirichletDistribution& reward_prior,
                       int n_reward_samples);

	virtual ~RewardPolicyBelief();
	
	/// Returns a newly allocated policy; the caller must delete it.
	virtual FixedDiscretePolicy* CalculatePosterior(Demonstrations<int, int>& D);
	
	/// Set number of samples
	void setNSamples(int n_policies_)
	{
		n_policies = n_policies_;
	}

	/// Set accuracy
	void setAccuracy(real epsilon_)
	{
		epsilon = epsilon_;
		assert(epsilon > 0);
        //n_policies = (int) ceil(pow((1 - gamma) * epsilon, -2.0));
        n_policies = (int) ceil(1.0 / epsilon);
        printf("# setting accuracy to %f -> n_policies = %d\n", 
               epsilon,
               n_policies);
	}
};

#endif
