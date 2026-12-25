# Rules of the dispatch solver

What must hold for any watercourse and any input, and how it is tested. A
mechanism that follows from none of these rules does not belong in the solver.
Change a rule by an argument, not because a benchmark improved. The
[paper](../paper/paper.typ) derives the equations, and `optimization::nlp::sqp`
implements them.

With the on/off decisions fixed, the controls `u` are turbine flows, tunnel
flows and releases. Simulation gives the rest: storages, levels, pressures,
gate positions and power, `y = F(u)`. The solver finds

    maximize    income(u, F(u))
    subject to  limits(u, F(u)) ≤ 0.

1. **Every point is a simulation.** Water balances and pressure laws hold at
   every point the solver compares, the first one included. Only an operating
   limit can be violated. Violations at two points can then be compared.
   Controls themselves always stay within their limits.
2. **One loop.** The same steps raise income and restore limits. Which of the
   two judges a step follows from one comparison: does the model predict more
   income than the current violation? There are no phases to get stuck in.
3. **The prediction judges the step.** A step is accepted if it realizes a
   fixed share of what the linearized laws predict. The step length follows
   the same comparison. At first, every quantity may move to any value within
   its limits, however far outside them it is.
4. **Fresh derivatives.** Every step linearizes the laws at the point where it
   starts, and so does each iteration that completes a simulated point.
   Repeating a step with old derivatives costs as much and gains less, and far
   from the last point it diverges.
5. **One way to stop.** The solve ends when the best step would change income
   and violation by less than the accuracy asked for. There are no counters,
   windows or patience settings.
6. **One set of accuracies.** All follow from `numerics::accuracy`.
7. **Absent means absent.** A missing limit is infinite before anything is
   scaled. No large number stands for it.
8. **Time steps are a separate question.** The solver works on given steps.
   Refining them and the independent replay use its result, not its state.
9. **Limits found later do not reopen the plan.** Finer steps or a replay can
   show a violated limit that the solve did not know. The next solve makes the
   smallest change that obeys it, and does not search for income again.

## Tests of the rules

- **Input:** shift prices and inflows by 1% and vary horizon and gates. Count
  the plans that reach a verified schedule, not only the best income.
- **Tuning:** multiply and divide each internal constant by four. Time may
  change. Success and income may not, beyond the accuracy asked for.
- **Start:** the same plan from other controls must reach the same income.
