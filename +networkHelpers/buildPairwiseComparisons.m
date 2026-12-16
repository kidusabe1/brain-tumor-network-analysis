% Summarize the three group comparisons and apply a Bonferroni correction across them.
function rows = buildPairwiseComparisons(metric,k,effect,values,groups,knownP,nPerm)
first = ["glioma"; "meningioma"; "glioma"];
second = ["control"; "control"; "meningioma"];
comparison = ["Glioma vs. control"; "Meningioma vs. control"; "Glioma vs. meningioma"];
p = nan(3,1);
descriptive = nan(3,4);
for j = 1:3
    a = values(groups == first(j) & isfinite(values));
    b = values(groups == second(j) & isfinite(values));
    if ~isempty(knownP)
        p(j) = knownP(j);
    elseif ~isempty(a) && ~isempty(b)
        p(j) = networkHelpers.permutationTest(a,b,nPerm);
    end
    descriptive(j,:) = [mean(a), mean(b), numel(a), numel(b)];
end
rows = networkHelpers.buildResultsTable(repmat("Post-hoc",3,1),repmat(metric,3,1), ...
    repmat(k,3,1),repmat(effect,3,1),comparison,p,descriptive);
tested = isfinite(p);
rows.BonferroniN(:) = numel(comparison);
rows.BonferroniP(tested) = min(1,numel(comparison) * p(tested));
end
