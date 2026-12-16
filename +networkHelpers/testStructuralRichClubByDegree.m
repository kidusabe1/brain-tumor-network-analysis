% Test structural rich-club group and interaction effects at each degree threshold and run qualifying post-hoc comparisons.
function [models,pairs,skipped] = testStructuralRichClubByDegree(curves,T,nPerm)
% Original structural per-k tests, using the shared scan order and SC total-weight units.
state = rng;
restore = onCleanup(@() rng(state));
data = T(:,{'time','group','age','sex','subject','totalw'});
data.Properties.VariableNames = {'session','group','age','sex','ids','cov'};
[~,first,scanSubject] = unique(data.ids,'stable');
subjectGroup = string(data.group(first));
formula = 'metric ~ session*group + age + sex + cov + (1|ids)';
pre = data.session == 'pre';
[matched,postRow] = ismember(data.ids(pre),data.ids(~pre));
groups = string(data.group(pre));
names = ["Binary rich club","Weighted rich club"];
models = table('Size',[0 4],'VariableTypes',{'string','double','double','double'}, ...
    'VariableNames',{'Metric','K','GroupPermutationP','InteractionPermutationP'});
skipped = table('Size',[0 3],'VariableTypes',{'string','double','string'}, ...
    'VariableNames',{'Metric','K','Reason'});
pairs = networkHelpers.buildResultsTable(strings(0,1),strings(0,1),zeros(0,1),strings(0,1), ...
    strings(0,1),zeros(0,1),zeros(0,4));
for graph = 1:2
    name = names(graph);
    for k = 1:size(curves,2)
        values = curves(:,k,graph);
        if any(~isfinite(values))
            skipped(end+1,:) = {name,k,"Undefined for at least one scan"};
            continue
        elseif max(values)-min(values) <= 1e-10*max(1,max(abs(values)))
            skipped(end+1,:) = {name,k,"Constant across scans"};
            continue
        end
        fprintf('SC %s, k = %d of %d\n',name,k,size(curves,2));
        data.metric = values;
        [pg,pi] = permuteAdvancedModel(data,formula,subjectGroup,scanSubject,nPerm);
        models(end+1,:) = {name,k,pg,pi};
        baseline = values(pre);
        if pg < 0.05
            pairs = [pairs; networkHelpers.buildPairwiseComparisons(name,k,"Baseline",baseline,groups,[],nPerm)];
        end
        if pi < 0.05
            followup = values(~pre);
            delta = followup(postRow(matched))-baseline(matched);
            pairs = [pairs; networkHelpers.buildPairwiseComparisons(name,k,"Paired change",delta,groups(matched),[],nPerm)];
        end
    end
end
end

function [groupP, interactionP] = permuteAdvancedModel(T, formula, subjectGroup, scanSubject, nPermutations)
% Use the original subject-level shuffle. No per-k diagnostic figures.
observed = groupF(anova(fitlme(T,formula)));
shuffledF = nan(nPermutations,2);
rng(3)
for p = 1:nPermutations
    shuffledGroup = subjectGroup(randperm(numel(subjectGroup)));
    permData = T;
    permData.group = categorical(shuffledGroup(scanSubject),categories(T.group));
    shuffledF(p,:) = groupF(anova(fitlme(permData,formula)));
end
p = (1 + sum(shuffledF >= observed,1)) / (nPermutations + 1);
groupP = p(1);
interactionP = p(2);
end

function F = groupF(a)
terms = string(a.Term);
groupRow = terms == "group";
interactionRow = terms == "session:group" | terms == "group:session";
assert(nnz(groupRow)==1 && nnz(interactionRow)==1, ...
    "Expected group and group-by-session F-statistics.");
F = [a.FStat(groupRow), a.FStat(interactionRow)];
assert(all(isfinite(F)), "The mixed model returned a nonfinite F-statistic.");
end
