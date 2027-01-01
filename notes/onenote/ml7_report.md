# ml7 report: S13 Reinforcement Learning (all in ch34; labels ch34:ml-13-k; tag ML13\#k; 29 questions, 14 interview-tagged)
Existing (not rewritten, linked in words): ch34:mdp (Bellman, contraction, VI on swimmer), ch34:qlearn (Q-learning, DQN mention), ch34:pg (REINFORCE, baseline). Each bullet below maps to written questions (more specific angle than the existing ones).
| bullet | topics | label(s) |
|---|---|---|
| 13.1 | foundations, sequential decision making | ml-13-1 (RL vs supervised vs optimal control, discount, credit assignment) |
| 13.2 | agent, environment, state, action, reward, policy | ml-13-1 |
| 13.3 | MDP | ml-13-2 (Markov property, V=(I-gP)^-1 r, deterministic optimal policy); also ch34:mdp |
| 13.4 | POMDP | ml-13-3 (belief update, tiger problem, memory) |
| 13.5 | transition probabilities, reward functions | ml-13-2, ml-13-4 |
| 13.6 | policies, V, Q | ml-13-4 (V,Q,A, four Bellman eqs), ml-13-2 |
| 13.7 | Bellman expectation and optimality | ml-13-4, ml-13-6; ch34:mdp (derivation, contraction) |
| 13.8 | policy evaluation, improvement, iteration | ml-13-5 (improvement theorem proof, termination), ml-13-2 |
| 13.9 | value iteration | ml-13-6 (error bounds, stopping rule, gamma->1); ch34:mdp |
| 13.10 | Monte Carlo | ml-13-7 (first/every visit, exploring starts), ml-13-13 (off-policy IS) |
| 13.11 | TD learning | ml-13-8 (TD(0), n-step, TD(lambda), random-walk numbers); ch34:qlearn |
| 13.12 | SARSA, Q-learning | ml-13-9 (cliff walking), ml-13-10 (maximisation bias, double Q); ch34:qlearn |
| 13.13 | exploration vs exploitation | ml-13-11 (UCB1 regret proof), ml-13-12 |
| 13.14 | epsilon-greedy, softmax, UCB | ml-13-11, ml-13-12 (also Thompson, optimism) |
| 13.15 | DQN | ml-13-14 (replay, target net, Double/dueling/PER, truncation), ml-13-15 (deadly triad, Baird) |
| 13.16 | policy gradient methods | ml-13-16 (theorem proof, numeric check), ch34:pg |
| 13.17 | REINFORCE | ml-13-17 (variance vs horizon, reward-to-go, saturation), ch34:pg (baseline) |
| 13.18 | actor-critic | ml-13-18 |
| 13.19 | A2C/A3C | ml-13-18 (A2C/A3C), ml-13-19 (GAE) |
| 13.20 | PPO | ml-13-20 (clipping, four cases, experiment, figure) |
| 13.21 | DDPG | ml-13-21 (DPG theorem verified on LQ, TD3) |
| 13.22 | SAC | ml-13-22 (soft Bellman, Boltzmann policy proof, alpha sweep) |
| 13.23 | model-based vs model-free | ml-13-23 (Dyna-Q, model error) |
| 13.24 | offline RL, imitation learning | ml-13-24 (offline RL, distribution shift), ml-13-25 (BC vs DAgger) |
| 13.25 | multi-agent RL | ml-13-26 (non-stationarity, matching pennies, IQL, CTDE) |
| 13.26 | reward shaping, sparse rewards, reward hacking | ml-13-27 (potential-based proof), ml-13-28 (sparse, Goodhart) |
| 13.27 | stability, sample efficiency, convergence | ml-13-29, ml-13-15, ml-13-6 |
## Figures (5): ch34_ml_cliff (ml-13-9/10), ch34_ml_bandit (11), ch34_ml_ppo (20), ch34_ml_dyna (23), ch34_ml_marl (26); scripts fig_ml7_*.py; verification scripts ml7_verify_a..i.py, ml7_env.py (numpy gridworld/DP helpers).
## Caveats
- No deep-learning library: DQN, DDPG/TD3, SAC, PPO with networks, CTDE methods, GAIL, CQL/IQL, Retrace/V-trace, Rainbow were described, not run; tabular/linear/numpy toys verify the mechanisms.
- Quoted from memory (flagged in text): Singh-Yee greedy-policy bound, Lai-Robbins, SARSA GLIE and Tsitsiklis-Van Roy convergence, Agarwal et al. softmax PG, Ng-Harada-Russell necessity, Ross et al. DAgger rates, boat-racing example, Konda-Tsitsiklis, Sutton-Barto batch TD, simulation-lemma order, Atari/DQN constants.
- Unverified explanation: slow shaped-Q-learning seeds in ml-13-27 (wall-bump bonus) was not tested.
- Toy results use my own small environments (slippery 5x5 grid, 8x8 grid, cliff 4x12, maze 6x9, bandits); numbers are not benchmark claims. SARSA greedy path settled in only 75% of runs at 500 episodes.
