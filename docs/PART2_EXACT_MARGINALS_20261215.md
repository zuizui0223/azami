# Part II exact marginal scoring and spatial sensitivity

This is a follow-up after inspecting all marginal estimates. Keep the original joint decision. Report all six species by trait comparisons. No observer fields, thinning, retraining of the climate overlap model or new predictor selection.

Reuse the final saved climate coefficients and training scales, the same 161,089 records, three spatial folds, 512-neighbour kernel with boundary ties, and the same global block weights. For each trait compute E|X-y| minus half E|X-X'| by weighted sorted sums for both empirical forecasts. Check against direct finite sums with ties and nonuniform weights.

Report 1 minus conditional divided by baseline loss aggregated before division. Report introduced minus native skill. Use the same 399 positive spatial multiplier replicates, reweighting training probabilities and evaluation mass together. Keep folds, climate weights, scales and neighbourhoods fixed. Use sorted zero-based ranks 19 and 379 for descriptive 5th and 95th limits. Also show sensitivity to omitting each evaluation fold from aggregation while retaining its role in other training folds. These are post hoc conditional diagnostics without multiplicity control. Do not infer temporal or genetic mechanisms.
