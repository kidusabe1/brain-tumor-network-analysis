% Test group and group-by-time effects by shuffling group labels across participants while keeping each participant's scans together.
% since we ran many individual parametric tests, and we needed the
% permutation results for each of it, then we put together this helper
% function so we can:
% input the fitted linear mixed model (lme), the
% parametric anova result (a of each metric), the subject group
% (subjgroup), subject index per matrix (scansubj) and number of permutations
% (nperm)
%
% output: p_group, p_inter and specific plots for group effects and group x
% time effect

% subjgroup and scansubj need to be computed once prior for each lme:
% example: 
% 1. [subjects, ia, scansubj] = unique(all_subjID, 'stable');
% ---------------------> all_subjID = the list with all the IDs of the
% subjects, arranged first preop session, then postop

% 2. subjgroup = string(group(ia));

function [p_group, p_inter] = lme_perm(lme, a, subjgroup, scansubj, nperm)
Fobs_group = a.FStat(strcmp(a.Term, 'group'));      %group effect
Fobs_inter = a.FStat(strcmp(a.Term, 'group:time')); %time x group interaction
nsubj      = numel(subjgroup);

T_base  = lme.Variables;
formula = char(lme.Formula); %automatically takes the regression formula that the lme used
%no need for hard-coding

Fperm_group = zeros(nperm, 1);
Fperm_inter = zeros(nperm, 1);

rng(3) %seed, always returns same values of the permutation
for p = 1:nperm
    shuffled = subjgroup(randperm(nsubj));
    Tperm = T_base;
    Tperm.group = categorical(shuffled(scansubj), ["control", "glioma", "meningioma"]);
    aperm = anova(fitlme(Tperm, formula));
    Fperm_group(p) = aperm.FStat(strcmp(aperm.Term, 'group'));
    Fperm_inter(p) = aperm.FStat(strcmp(aperm.Term, 'group:time'));
end


p_group = (sum(Fperm_group >= Fobs_group) + 1) / (nperm + 1);
p_inter = (sum(Fperm_inter >= Fobs_inter) + 1) / (nperm + 1);

%plot of the null distribution (like Part III)
figure
subplot(1, 2, 1)
histogram(Fperm_group); xline(Fobs_group, 'r', 'LineWidth', 2)
title('Group effect'); xlabel('F')
subplot(1, 2, 2)
histogram(Fperm_inter); xline(Fobs_inter, 'r', 'LineWidth', 2)
title('Group x time'); xlabel('F')

end
