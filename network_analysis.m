%% Network analysis with degree-based structural rich club
%% LOADING DATA
%% settings
analysisDir = fileparts(mfilename('fullpath'));
dataDir = fullfile(fileparts(analysisDir),'btc_data');
paths = networkHelpers.resultFolders();
bctDir = getenv('BCT_ROOT');
if isempty(bctDir)
    bctDir = fullfile(getenv('HOME'),'Desktop','NN','BCT','2019_03_03_BCT');
end
if isfolder(bctDir), addpath(bctDir); end % add BCT to the path, change to your own folder
assert(~isempty(which('rich_club_wu')), 'Set BCT_ROOT to the BCT 2019 folder.');
Tprop = 0.25; % keep 25% strongest connections
nrandom = 100; % random networks per scan
numberOfPermutations = 1000;  

%% loading the data
folders = [dir(fullfile(dataDir,'preop/sub-*')); dir(fullfile(dataDir,'postop/sub-*'))]; % one folder per scan, before surgery first
m = numel(folders); % number of scans
n = 68; % number of regions
dti.connectivity = zeros(n, n, 1, m); 
fmri.connectivity = zeros(n, n, 1, m);
for i = 1:m % each scan
    scan = [folders(i).folder '/' folders(i).name];
    dti.connectivity(:, :, 1, i) = ...
    round(load([scan '/SC/weights.txt'])*75000); % number of streamlines, the file is divided by 75000
    fmriscan = load([scan '/FC.mat']);
    fmri.connectivity(:, :, 1, i) = ...
    fmriscan.FC_cc_DK68.*~eye(n); % correlations without the diagonal
end
dti.subjects = {folders.name}';
regions = readtable([scan '/SC/centres.txt'], ...
'FileType', 'text', 'ReadVariableNames', false);
dti.regionDescriptions = regions.Var1;

%% groups, age, sex and scores
participants1 = readtable(fullfile(dataDir,'preop/participants.tsv'), ...
'FileType', 'text', 'Delimiter', '\t','TreatAsMissing','n/a');
participants2 = readtable(fullfile(dataDir,'postop/participants.tsv'), ...
'FileType', 'text', 'Delimiter', '\t','TreatAsMissing','n/a');
post = contains({folders.folder}', 'postop'); % 1 is after surgery
[~, rows] = ismember(dti.subjects, participants1.participant_id); % row of each scan in the table
age = participants1.age(rows);
sex = participants1.sex(rows);
tumorsize = participants1.tumorSize_cubCm_(rows); % in cubic cm, before surgery
tumortype = participants1.tumorType_Grade(rows);
group = repmat("glioma", m, 1);
group(startsWith(tumortype, 'Meningioma')) = "meningioma";
group(strcmp(tumortype, 'none')) = "control";
ids = string(dti.subjects); % subject of each scan
session = repmat("pre", m, 1);
session(post) = "post";
pre = session == "pre"; % 1 is before surgery

controls1 = find(strcmp(group, 'control') & ~post); % indices of each group before surgery
glioma1 = find(strcmp(group, 'glioma') & ~post);
meningioma1 = find(strcmp(group, 'meningioma') & ~post);
controls2 = find(strcmp(group, 'control') & post); % indices of each group after surgery
glioma2 = find(strcmp(group, 'glioma') & post);
meningioma2 = find(strcmp(group, 'meningioma') & post);
patients1 = [glioma1; meningioma1];
patients2 = [glioma2; meningioma2];
nscans = [numel(controls1) numel(glioma1) numel(meningioma1); ... % number of scans per group, before and after
numel(controls2) numel(glioma2) numel(meningioma2)]

scoreDescriptions = {'reaction time', 'planning', 'working memory', ...
'reappraisal', 'suppression'};
scoreNames = {'RTI_fiveRT', 'SOC_prob_minmoves', 'SSP_spanlength', ... % names in the table
'ERQReappraisal', 'ERQSuppression'};
[~, rows2] = ismember(dti.subjects(post), participants2.participant_id);
scores = [participants1{rows(~post), scoreNames}; ...
participants2{rows2, scoreNames}];

%% quality control
check = false(m, 1);
S = zeros(m, 4);
density_original = zeros(m, 1);
P = mean(dti.connectivity > 0, 4); % prevalence of each structural connection (i.4d)
for i = 1:m
    W = dti.connectivity(:, :, 1, i);
    Wfc = fmri.connectivity(:, :, 1, i);
    check(i) = isequal(W, W') & isequal(Wfc, Wfc'); % symmetric
    B = double(W > 0);
    C = B + eye(size(B));
    S(i, 1) = mean(nonzeros(W)); % average number of streamlines
    S(i, 2) = mean(P(B == 1)); % average prevalence of existing connections
    S(i, 3) = mean(P(C == 0)); % average prevalence of missing connections
    S(i, 4) = mean(squareform(Wfc)); % average functional connectivity
    density_original(i) = density_und(W);
end
sum(check) % number of symmetric scans, has to be all scans (i.3c)
outliers = cell(4, 1);
for k = 1:4 % for each column of S
    s = sort(S(:, k));
    Q1 = s(round(m/4)); % first quartile boundary
    Q3 = s(round(3*m/4));
    IQR = Q3 - Q1;
    out = S(:, k) < Q1 - 1.5*IQR | S(:, k) > Q3 + 1.5*IQR;
    outliers{k} = [dti.subjects(out) num2cell([post(out) S(out, k)])]; % outliers, 1 is after surgery
    outliers{k}
end
density_groups = [mean(density_original(controls1)) mean(density_original(glioma1)) mean(density_original(meningioma1)); ... % structural density of each group, before and after
mean(density_original(controls2)) mean(density_original(glioma2)) mean(density_original(meningioma2))]
save(fullfile(paths.qc,'quality_control.mat'), 'nscans', 'check', 'S', 'outliers', 'density_original', 'density_groups');

%% FUNCTIONAL NETWORKS
%% thresholding and total weight
Wfc_thresProp = zeros(n, n, m);
density_fc = zeros(m, 1);
totalSum_fc = zeros(m, 1);
for i = 1:m
    Wfc_indiv = fmri.connectivity(:, :, 1, i);
    Wfc_indiv(Wfc_indiv < 0) = 0; % set negative weights to 0 (ii.8 adv)
    Wfc_thresProp(:, :, i) = ...
    threshold_proportional(Wfc_indiv, Tprop);
    totalSum_fc(i) = sum(sum(Wfc_thresProp(:, :, i)))/2; % total weight of the 25% network (iii.7h), every connection counted once (i.4a)
    density_fc(i) = density_und(Wfc_thresProp(:, :, i));
end
[min(density_fc) max(density_fc)] % check the density
pweight_fc = [networkHelpers.permutationTest(totalSum_fc(controls1), totalSum_fc(glioma1), numberOfPermutations) ... % total weight of controls vs glioma and meningioma, before surgery
networkHelpers.permutationTest(totalSum_fc(controls1), totalSum_fc(meningioma1), numberOfPermutations); ...
networkHelpers.permutationTest(totalSum_fc(controls2), totalSum_fc(glioma2), numberOfPermutations) ... % after surgery
networkHelpers.permutationTest(totalSum_fc(controls2), totalSum_fc(meningioma2), numberOfPermutations)]

%% binary networks and random networks
Afc = double(Wfc_thresProp > 0); % binary networks
Arandomfc = zeros(n, n, nrandom, m);
rng(3) % same random numbers every time
for i = 1:m
    for j = 1:nrandom % random networks with the same degrees
        Arandomfc(:, :, j, i) = randmio_und(Afc(:, :, i), 10);
    end
end
nnz(Afc(:, :, 1) - Arandomfc(:, :, 1, 1))/2 % connections that differ between a scan and its random network, has to be above 0

%% global efficiency, binary
GEfc = zeros(m, 1);
GErandom = zeros(m, nrandom);
for i = 1:m
    GEfc(i) = efficiency_bin(Afc(:, :, i));
    for j = 1:nrandom
        GErandom(i, j) = efficiency_bin(Arandomfc(:, :, j, i));
    end
end
GEnormalizedfc = GEfc./mean(GErandom, 2);

%% path length, binary
Lfc = zeros(m, 1);
Lrandom = zeros(m, nrandom);
for i = 1:m
    D = squareform(distance_bin(Afc(:, :, i)));
    Lfc(i) = mean(D(D < Inf)); % only pairs with a path between them
    for j = 1:nrandom
        Drandom = squareform(distance_bin(Arandomfc(:, :, j, i)));
        Lrandom(i, j) = mean(Drandom(Drandom < Inf));
    end
end
Lnormalizedfc = Lfc./mean(Lrandom, 2);

%% clustering, binary
Cfc = zeros(m, 1);
Crandom = zeros(m, nrandom);
for i = 1:m
    Cfc(i) = mean(clustering_coef_bu(Afc(:, :, i)));
    for j = 1:nrandom
        Crandom(i, j) = mean(clustering_coef_bu(Arandomfc(:, :, j, i)));
    end
end
Cnormalizedfc = Cfc./mean(Crandom, 2);

%% modularity, binary
Qfc = zeros(m, 1);
modulesfc = zeros(n, m); % module of each region
for i = 1:m
    [modulesfc(:, i), Qfc(i)] = modularity_und(Afc(:, :, i)); % binary network (iv.1a)
end

%% number of modules
nmodulesfc = max(modulesfc)';

%% number of regions in the largest module
largestfc = zeros(m, 1);
for i = 1:m
    M = modulesfc(:, i);
    largestfc(i) = max(histc(M, 1:max(M)));
end

%% modules of the controls
Wcontrolsfc = mean(fmri.connectivity(:, :, 1, controls1), 4); % average network of the controls before surgery
Wcontrolsfc(Wcontrolsfc < 0) = 0;
Wcontrolsfc = threshold_proportional(Wcontrolsfc, Tprop);
[Mfc, Q] = modularity_und(Wcontrolsfc);
modulesizesfc = histc(Mfc, 1:max(Mfc))' % number of regions per module
[~, I] = sort(Mfc);
figure; imagesc(Wcontrolsfc(I, I)); colorbar % regions ordered by module
title('functional network of the controls');

%% intramodule weight, own modules of the scan
intrafc = zeros(m, 1);
for i = 1:m
    W = Wfc_thresProp(:, :, i);
    M = modulesfc(:, i);
    intramodule = ( M == M' ); % both regions in the same module (iv.1e)
    intrafc(i) = mean(W(intramodule & W > 0));
end

%% intermodule weight, own modules of the scan
interfc = zeros(m, 1);
for i = 1:m
    W = Wfc_thresProp(:, :, i);
    M = modulesfc(:, i);
    intermodule = ( M ~= M' ); % regions in different modules (iv.1e)
    interfc(i) = mean(W(intermodule & W > 0));
end

%% strength of each region
strengthfc = zeros(n, m);
for i = 1:m
    strengthfc(:, i) = sum(Wfc_thresProp(:, :, i), 2);
end

%% betweenness of each region, weighted
BCfc = zeros(n, m);
for i = 1:m
    W = Wfc_thresProp(:, :, i);
    W(W > 0) = 1./W(W > 0); % strong connections are short
    BCfc(:, i) = betweenness_wei(W);
end

%% closeness of each region, weighted
closenessfc = zeros(n, m);
for i = 1:m
    W = Wfc_thresProp(:, :, i);
    W(W > 0) = 1./W(W > 0); % strong connections are short
    E = 1./distance_wei(W); % 0 for regions without a path between them
    E(E == Inf) = 0; % diagonal
    closenessfc(:, i) = sum(E, 2)/(n - 1);
end

%% within-module degree z-score of each region, weighted
zfc = zeros(n, m);
for i = 1:m
    zfc(:, i) = module_degree_zscore(Wfc_thresProp(:, :, i), modulesfc(:, i)); % own modules of the scan (iv.3d)
end

%% participation coefficient of each region, weighted
Pfc = zeros(n, m);
for i = 1:m
    Pfc(:, i) = participation_coef(Wfc_thresProp(:, :, i), modulesfc(:, i)); % own modules of the scan (iv.3d)
end

%% hubs of each scan
hubsfc = false(n, m); % 1 if the region is a hub in this scan
for i = 1:m
    hubscore = zeros(n, 1); % count top 14 (20%) of each metric
    [~, I] = sort(strengthfc(:, i), 'descend');
    hubscore(I(1:14)) = hubscore(I(1:14)) + 1;
    [~, I] = sort(BCfc(:, i), 'descend');
    hubscore(I(1:14)) = hubscore(I(1:14)) + 1;
    [~, I] = sort(closenessfc(:, i), 'descend');
    hubscore(I(1:14)) = hubscore(I(1:14)) + 1;
    [~, I] = sort(zfc(:, i), 'descend');
    hubscore(I(1:14)) = hubscore(I(1:14)) + 1;
    [~, I] = sort(Pfc(:, i), 'descend');
    hubscore(I(1:14)) = hubscore(I(1:14)) + 1;
    hubsfc(:, i) = hubscore >= 3; % at least 3 of 5 metrics (iv.3e)
end
R = sum(hubsfc(:, controls1), 2); % in how many controls each region is a hub, before surgery (iv.3a)
[~, I] = sort(R, 'descend');
hublistfc = [dti.regionDescriptions(I(1:14)) num2cell(R(I(1:14)))]

%% number of hubs
nhubsfc = sum(hubsfc)';

%% hub strength: average strength of the hubs
hubstrengthfc = zeros(m, 1);
for i = 1:m
    hubstrengthfc(i) = mean(strengthfc(hubsfc(:, i), i));
end

%% rich club of the hubs, weighted
richclubfc = zeros(m, 1);
Rrandom = zeros(m, nrandom);
rng(3)
for i = 1:m
    W = Wfc_thresProp(:, :, i);
    hubs = hubsfc(:, i);
    strongest = sort(squareform(W), 'descend'); % all weights, strongest first
    w = nonzeros(squareform(W(hubs, hubs))); % weights between the hubs
    richclubfc(i) = sum(w)/sum(strongest(1:numel(w))); % divided by the same number of strongest weights
    for j = 1:nrandom
        B = randmio_und(W, 10); % also moves the weights
        w = nonzeros(squareform(B(hubs, hubs)));
        Rrandom(i, j) = sum(w)/sum(strongest(1:numel(w)));
    end
end
Rnormalizedfc = richclubfc./mean(Rrandom, 2); % above 1 is a rich club

%% rich club weight
wrcfc = zeros(m, 1);
for i = 1:m
    hubs = hubsfc(:, i);
    wrcfc(i) = mean(nonzeros(Wfc_thresProp(hubs, hubs, i)));
end

%% feeder weight
wfeederfc = zeros(m, 1);
for i = 1:m
    hubs = hubsfc(:, i);
    wfeederfc(i) = mean(nonzeros(Wfc_thresProp(hubs, ~hubs, i)));
end

%% local weight
wlocalfc = zeros(m, 1);
for i = 1:m
    hubs = hubsfc(:, i);
    wlocalfc(i) = mean(nonzeros(Wfc_thresProp(~hubs, ~hubs, i)));
end

%% highest k-core, binary
kcorefc = zeros(m, 1);
for i = 1:m
    kn = zeros(n, 1); % number of regions in each k-core
    for k = 1:n
        [~, kn(k)] = kcore_bu(Afc(:, :, i), k);
    end
    kcorefc(i) = sum(kn > 0);
end

%% all functional metrics together
metricDescriptions = {'global efficiency', 'path length', 'clustering', ...
'modularity', 'number of modules', 'largest module', 'intramodule weight', ...
'intermodule weight', 'hub strength', 'rich club', 'rich club weight', ...
'feeder weight', 'local weight', 'k-core', 'number of hubs'};
metricsfc = [GEnormalizedfc Lnormalizedfc Cnormalizedfc Qfc nmodulesfc largestfc ...
intrafc interfc hubstrengthfc Rnormalizedfc wrcfc wfeederfc wlocalfc kcorefc nhubsfc];
save(fullfile(paths.metrics,'functional_networks.mat'), 'ids', 'session', 'group', 'Wfc_thresProp', 'Afc', ...
'density_fc', 'totalSum_fc', 'pweight_fc', 'metricDescriptions', 'metricsfc', ...
'modulesfc', 'Mfc', 'modulesizesfc', 'strengthfc', 'BCfc', 'closenessfc', ...
'zfc', 'Pfc', 'hubsfc', 'hublistfc');

%% STRUCTURAL NETWORKS
%% thresholding and total weight
Wsc_thresProp = zeros(n, n, m);
density_sc = zeros(m, 1);
totalSum_sc = zeros(m, 1);
for i = 1:m
    Wsc_indiv = dti.connectivity(:, :, 1, i);
    Wsc_thresProp(:, :, i) = ...
    threshold_proportional(Wsc_indiv, Tprop);
    totalSum_sc(i) = sum(sum(Wsc_thresProp(:, :, i)))/2; % total weight of the 25% network (iii.7h), every connection counted once (i.4a)
    density_sc(i) = density_und(Wsc_thresProp(:, :, i));
end
[min(density_sc) max(density_sc)] % check the density
pweight_sc = [networkHelpers.permutationTest(totalSum_sc(controls1), totalSum_sc(glioma1), numberOfPermutations) ... % total weight of controls vs glioma and meningioma, before surgery
networkHelpers.permutationTest(totalSum_sc(controls1), totalSum_sc(meningioma1), numberOfPermutations); ...
networkHelpers.permutationTest(totalSum_sc(controls2), totalSum_sc(glioma2), numberOfPermutations) ... % after surgery
networkHelpers.permutationTest(totalSum_sc(controls2), totalSum_sc(meningioma2), numberOfPermutations)]

%% binary networks and random networks
Asc = double(Wsc_thresProp > 0); % binary networks
Arandomsc = zeros(n, n, nrandom, m);
rng(3) % same random numbers every time
for i = 1:m
    for j = 1:nrandom % random networks with the same degrees
        Arandomsc(:, :, j, i) = randmio_und(Asc(:, :, i), 10);
    end
end
nnz(Asc(:, :, 1) - Arandomsc(:, :, 1, 1))/2 % connections that differ between a scan and its random network, has to be above 0

%% global efficiency, binary
GEsc = zeros(m, 1);
GErandom = zeros(m, nrandom);
for i = 1:m
    GEsc(i) = efficiency_bin(Asc(:, :, i));
    for j = 1:nrandom
        GErandom(i, j) = efficiency_bin(Arandomsc(:, :, j, i));
    end
end
GEnormalizedsc = GEsc./mean(GErandom, 2);

%% path length, binary
Lsc = zeros(m, 1);
Lrandom = zeros(m, nrandom);
for i = 1:m
    D = squareform(distance_bin(Asc(:, :, i)));
    Lsc(i) = mean(D(D < Inf)); % only pairs with a path between them
    for j = 1:nrandom
        Drandom = squareform(distance_bin(Arandomsc(:, :, j, i)));
        Lrandom(i, j) = mean(Drandom(Drandom < Inf));
    end
end
Lnormalizedsc = Lsc./mean(Lrandom, 2);

%% clustering, binary
Csc = zeros(m, 1);
Crandom = zeros(m, nrandom);
for i = 1:m
    Csc(i) = mean(clustering_coef_bu(Asc(:, :, i)));
    for j = 1:nrandom
        Crandom(i, j) = mean(clustering_coef_bu(Arandomsc(:, :, j, i)));
    end
end
Cnormalizedsc = Csc./mean(Crandom, 2);

%% modularity, binary
Qsc = zeros(m, 1);
modulessc = zeros(n, m); % module of each region
for i = 1:m
    [modulessc(:, i), Qsc(i)] = modularity_und(Asc(:, :, i)); % binary network (iv.1a)
end

%% number of modules
nmodulessc = max(modulessc)';

%% number of regions in the largest module
largestsc = zeros(m, 1);
for i = 1:m
    M = modulessc(:, i);
    largestsc(i) = max(histc(M, 1:max(M)));
end

%% modules of the controls
P = mean(dti.connectivity(:, :, 1, controls1) > 0, 4); % prevalence of each connection in the controls before surgery
A = double(P >= 0.6); % connections of at least 60% of the controls
Wsum = sum(dti.connectivity(:, :, 1, controls1), 4);
Wcontrolssc = A.*(Wsum./(numel(controls1)*P + (P == 0))); % average number of streamlines
Wcontrolssc = threshold_proportional(Wcontrolssc, Tprop);
[Msc, Q] = modularity_und(Wcontrolssc);
modulesizessc = histc(Msc, 1:max(Msc))' % number of regions per module
[~, I] = sort(Msc);
figure; imagesc(log(Wcontrolssc(I, I) + 1)); colorbar % regions ordered by module
title('structural network of the controls');

%% intramodule weight, own modules of the scan
intrasc = zeros(m, 1);
for i = 1:m
    W = Wsc_thresProp(:, :, i);
    M = modulessc(:, i);
    intramodule = ( M == M' ); % both regions in the same module (iv.1e)
    intrasc(i) = mean(W(intramodule & W > 0));
end

%% intermodule weight, own modules of the scan
intersc = zeros(m, 1);
for i = 1:m
    W = Wsc_thresProp(:, :, i);
    M = modulessc(:, i);
    intermodule = ( M ~= M' ); % regions in different modules (iv.1e)
    intersc(i) = mean(W(intermodule & W > 0));
end

%% strength of each region
strengthsc = zeros(n, m);
for i = 1:m
    strengthsc(:, i) = sum(Wsc_thresProp(:, :, i), 2);
end

%% betweenness of each region, weighted
BCsc = zeros(n, m);
for i = 1:m
    W = Wsc_thresProp(:, :, i);
    W(W > 0) = 1./W(W > 0); % strong connections are short
    BCsc(:, i) = betweenness_wei(W);
end

%% closeness of each region, weighted
closenesssc = zeros(n, m);
for i = 1:m
    W = Wsc_thresProp(:, :, i);
    W(W > 0) = 1./W(W > 0); % strong connections are short
    E = 1./distance_wei(W); % 0 for regions without a path between them
    E(E == Inf) = 0; % diagonal
    closenesssc(:, i) = sum(E, 2)/(n - 1);
end

%% within-module degree z-score of each region, weighted
zsc = zeros(n, m);
for i = 1:m
    zsc(:, i) = module_degree_zscore(Wsc_thresProp(:, :, i), modulessc(:, i)); % own modules of the scan (iv.3d)
end

%% participation coefficient of each region, weighted
Psc = zeros(n, m);
for i = 1:m
    Psc(:, i) = participation_coef(Wsc_thresProp(:, :, i), modulessc(:, i)); % own modules of the scan (iv.3d)
end

%% hubs of each scan
hubssc = false(n, m); % 1 if the region is a hub in this scan
for i = 1:m
    hubscore = zeros(n, 1); % count top 14 (20%) of each metric
    [~, I] = sort(strengthsc(:, i), 'descend');
    hubscore(I(1:14)) = hubscore(I(1:14)) + 1;
    [~, I] = sort(BCsc(:, i), 'descend');
    hubscore(I(1:14)) = hubscore(I(1:14)) + 1;
    [~, I] = sort(closenesssc(:, i), 'descend');
    hubscore(I(1:14)) = hubscore(I(1:14)) + 1;
    [~, I] = sort(zsc(:, i), 'descend');
    hubscore(I(1:14)) = hubscore(I(1:14)) + 1;
    [~, I] = sort(Psc(:, i), 'descend');
    hubscore(I(1:14)) = hubscore(I(1:14)) + 1;
    hubssc(:, i) = hubscore >= 3; % at least 3 of 5 metrics (iv.3e)
end
R = sum(hubssc(:, controls1), 2); % in how many controls each region is a hub, before surgery (iv.3a)
[~, I] = sort(R, 'descend');
hublistsc = [dti.regionDescriptions(I(1:14)) num2cell(R(I(1:14)))]

%% number of hubs
nhubssc = sum(hubssc)';

%% hub strength: average strength of the hubs
hubstrengthsc = zeros(m, 1);
for i = 1:m
    hubstrengthsc(i) = mean(strengthsc(hubssc(:, i), i));
end

%% SC degree-based rich club (separate tests for each k)
scCurves = networkHelpers.computeStructuralRichClubCurves(squeeze(dti.connectivity),pre,nrandom);
save(fullfile(paths.richClub,'sc_rich_club_curves.mat'),'scCurves','ids','session','group');

%% rich club weight
wrcsc = zeros(m, 1);
for i = 1:m
    hubs = hubssc(:, i);
    wrcsc(i) = mean(nonzeros(Wsc_thresProp(hubs, hubs, i)));
end

%% feeder weight
wfeedersc = zeros(m, 1);
for i = 1:m
    hubs = hubssc(:, i);
    wfeedersc(i) = mean(nonzeros(Wsc_thresProp(hubs, ~hubs, i)));
end

%% local weight
wlocalsc = zeros(m, 1);
for i = 1:m
    hubs = hubssc(:, i);
    wlocalsc(i) = mean(nonzeros(Wsc_thresProp(~hubs, ~hubs, i)));
end

%% highest k-core, binary
kcoresc = zeros(m, 1);
for i = 1:m
    kn = zeros(n, 1); % number of regions in each k-core
    for k = 1:n
        [~, kn(k)] = kcore_bu(Asc(:, :, i), k);
    end
    kcoresc(i) = sum(kn > 0);
end

%% all structural metrics together
scDescriptions = metricDescriptions(~strcmp(metricDescriptions,'rich club'));
metricssc = [GEnormalizedsc Lnormalizedsc Cnormalizedsc Qsc nmodulessc largestsc ...
intrasc intersc hubstrengthsc wrcsc wfeedersc wlocalsc kcoresc nhubssc];
save(fullfile(paths.metrics,'structural_networks.mat'), 'ids', 'session', 'group', 'Wsc_thresProp', 'Asc', ...
'density_sc', 'totalSum_sc', 'pweight_sc', 'scDescriptions', 'metricssc', ...
'modulessc', 'Msc', 'modulesizessc', 'strengthsc', 'BCsc', 'closenesssc', ...
'zsc', 'Psc', 'hubssc', 'hublistsc');
save(fullfile(paths.intermediate,'fc_sc_random_reference_networks.mat'), 'Arandomfc', 'Arandomsc'); % randomized reference networks (iii)

%% STRUCTURE-FUNCTION COUPLING
%% correlation between structural and functional connections
updiag = triu(ones(n), 1) == 1; % upper triangle mask (v.3a)
coupling = zeros(m, 1);
for i = 1:m
    Wsc = dti.connectivity(:, :, 1, i);
    Wfc = fmri.connectivity(:, :, 1, i);
    coupling(i) = ... % log number of streamlines vs fc of connected pairs (v.3c)
    corr(log(Wsc(updiag & Wsc > 0) + 1), ...
    Wfc(updiag & Wsc > 0));
end

%% STATISTICS OF THE NETWORKS
%% table and subjects for the mixed model
T = table(group, session, age, sex, ids, ...
'VariableNames', {'group', 'time', 'age', 'sex', 'subject'});
T.group = categorical(T.group, ["control", "glioma", "meningioma"]); % controls are the reference group
T.time = categorical(T.time, ["pre", "post"]); % pre is the reference
T.sex = categorical(T.sex);
T.subject = categorical(T.subject);
[subjects, ia, scansubj] = unique(ids, 'stable'); % subject of each scan
subjgroup = group(ia); % group of each subject
nsubj = numel(subjects);

metrics = [metricsfc metricssc coupling];
metricNames = [strcat({'fc '}, metricDescriptions) strcat({'sc '}, scDescriptions) {'coupling'}];
couplingIndex = size(metrics,2);
networkIndices = 1:(couplingIndex-1);
totalw = [repmat(totalSum_fc,1,size(metricsfc,2)) repmat(totalSum_sc,1,size(metricssc,2))]; % total weight that belongs to each metric
weightcorrelation = [metricNames(networkIndices)' num2cell(diag(corr(totalw,metrics(:,networkIndices))))]; % correlation with total weight (iii.7h)

%% group means and standard deviations before and after surgery
before = zeros(couplingIndex, 6);
after = zeros(couplingIndex, 6);
for k = 1:couplingIndex % for each metric
    metric = metrics(:, k);
    before(k, :) = [mean(metric(pre & group == "control")) std(metric(pre & group == "control")) ...
    mean(metric(pre & group == "glioma")) std(metric(pre & group == "glioma")) ...
    mean(metric(pre & group == "meningioma")) std(metric(pre & group == "meningioma"))];
    after(k, :) = [mean(metric(post & group == "control")) std(metric(post & group == "control")) ...
    mean(metric(post & group == "glioma")) std(metric(post & group == "glioma")) ...
    mean(metric(post & group == "meningioma")) std(metric(post & group == "meningioma"))];
end
groupDescriptions = {'mean control', 'std control', 'mean glioma', 'std glioma', 'mean meningioma', 'std meningioma'};
table_before = array2table(before, 'RowNames', metricNames, 'VariableNames', groupDescriptions)
table_after = array2table(after, 'RowNames', metricNames, 'VariableNames', groupDescriptions)

rows4 = [1:4 16:19];
%% mixed model with permutations
testDescriptions = {'F group', 'F time', 'F group x time', ...
'p group', 'p time', 'p group x time', 'pperm group', 'pperm group x time'};
terms = {'group', 'time', 'group:time'};
F = zeros(couplingIndex, 3);
p = zeros(couplingIndex, 3); % parametric results
pperm = zeros(couplingIndex, 2); % permutation results
for k = networkIndices % for each metric
    T.metric = metrics(:, k);
    T.totalw = totalw(:, k); % total weight as covariate
    lme = fitlme(T, 'metric ~ group*time + age + sex + totalw + (1|subject)'); % fit model
    a = anova(lme);
    [~, I] = ismember(terms, a.Term); % rows of the 3 effects
    F(k, :) = a.FStat(I);
    p(k, :) = a.pValue(I);
    [pperm(k, 1), pperm(k, 2)] = networkHelpers.lme_perm(lme, a, subjgroup, scansubj, numberOfPermutations);
    sgtitle(metricNames{k}); % name of the metric above the null distributions
end

%% mixed model for the coupling, with both total weights
T.metric = coupling;
T.totalw_fc = totalSum_fc;
T.totalw_sc = totalSum_sc;
lme = fitlme(T, 'metric ~ group*time + age + sex + totalw_fc + totalw_sc + (1|subject)');
a = anova(lme);
[~, I] = ismember(terms, a.Term);
F(couplingIndex, :) = a.FStat(I);
p(couplingIndex, :) = a.pValue(I);
[pperm(couplingIndex, 1), pperm(couplingIndex, 2)] = networkHelpers.lme_perm(lme, a, subjgroup, scansubj, numberOfPermutations);
sgtitle(metricNames{couplingIndex});

%% table of the results
table_statistics = array2table([F p pperm], 'RowNames', metricNames, 'VariableNames', testDescriptions)
% Original reference for the 15-metric analysis before separate SC rich-club testing
% bonferroni = 0.05/15 % 15 metrics per network (iii.4a)
save(fullfile(paths.metrics,'network_metrics_mixed_models.mat'), 'ids', 'session', 'group', 'metricNames', 'metrics', 'totalw', ...
'weightcorrelation', 'table_before', 'table_after', 'table_statistics');

%% post-hoc test for the significant interaction effects
bonferroni = 0.05/3 % 3 comparisons
posthoc = zeros(0,12); % one row per metric
for k = find(pperm(:, 2) < 0.050)' % metrics with a group x time effect
    display(metricNames{k});
    rng(3)
    metric = metrics(:, k);
    change = zeros(nsubj, 1); % change score per subject: post - pre
    for s = 1:nsubj
        prescan = find(ids == subjects(s) & session == "pre");
        postscan = find(ids == subjects(s) & session == "post");
        change(s) = mean(metric(postscan)) - mean(metric(prescan)); % NaN if a session is missing
    end
    con_s = subjgroup == "control" & ~isnan(change); % only subjects with both sessions
    gli_s = subjgroup == "glioma" & ~isnan(change);
    men_s = subjgroup == "meningioma" & ~isnan(change);
    [sum(con_s) sum(gli_s) sum(men_s)] % number of subjects per group
    [mean(change(con_s)) std(change(con_s)) mean(change(gli_s)) ...
    std(change(gli_s)) mean(change(men_s)) std(change(men_s))] % mean and std of change per group

    % which groups differ in their change
    p_change_gli_con = networkHelpers.permutationTest(change(gli_s), change(con_s), numberOfPermutations)
    p_change_men_con = networkHelpers.permutationTest(change(men_s), change(con_s), numberOfPermutations)
    p_change_gli_men = networkHelpers.permutationTest(change(gli_s), change(men_s), numberOfPermutations)

    % does each group change significantly (paired sign-flip test)
    groups = {con_s, gli_s, men_s};
    p_within = zeros(1, 3);
    for g = 1:3
        x = change(groups{g});
        nulldist = zeros(10000, 1);
        for i = 1:10000
            signs = (rand(numel(x), 1) > 0.5)*2 - 1; % random +1 or -1 per subject
            nulldist(i) = mean(x.*signs); % mean change if pre and post were swapped at random
        end
        p_within(g) = mean(abs(nulldist) >= abs(mean(x))); % two-sided
    end
    p_within % control, glioma, meningioma
    posthoc = [posthoc; mean(change(con_s)) std(change(con_s)) mean(change(gli_s)) ...
    std(change(gli_s)) mean(change(men_s)) std(change(men_s)) ...
    p_change_gli_con p_change_men_con p_change_gli_men p_within];
end
table_posthoc = array2table(posthoc, 'RowNames', metricNames(pperm(:, 2) < 0.05), ...
'VariableNames', [groupDescriptions {'p glioma vs control', 'p meningioma vs control', ...
'p glioma vs meningioma', 'p within control', 'p within glioma', 'p within meningioma'}])
save(fullfile(paths.metrics,'network_metrics_interaction_posthoc.mat'), 'table_posthoc');

%% post-hoc test for the significant group effects: which groups differ before surgery
con = pre & group == "control";
gli = pre & group == "glioma";
men = pre & group == "meningioma";
posthocgroup = zeros(0,3); % one row per metric
for k = find(pperm(:, 1) < 0.05)' % metrics with a group effect
    display(metricNames{k});
    metric = metrics(:, k);
    p_gli_con = networkHelpers.permutationTest(metric(gli), metric(con), numberOfPermutations)
    p_men_con = networkHelpers.permutationTest(metric(men), metric(con), numberOfPermutations)
    p_gli_men = networkHelpers.permutationTest(metric(gli), metric(men), numberOfPermutations)
    posthocgroup = [posthocgroup; p_gli_con p_men_con p_gli_men];
end
table_posthocgroup = array2table(posthocgroup, 'RowNames', metricNames(pperm(:, 1) < 0.05), ...
'VariableNames', {'p glioma vs control', 'p meningioma vs control', 'p glioma vs meningioma'})
save(fullfile(paths.metrics,'network_metrics_baseline_posthoc.mat'), 'table_posthocgroup');

%% check with the 15% threshold
metrics15 = zeros(m, 8); % columns: global efficiency, path length, clustering and modularity, first fc and then sc
for d = 1:2 % 1 is fc, 2 is sc
    rng(3)
    for i = 1:m
        if d == 1
            W = fmri.connectivity(:, :, 1, i);
        else
            W = dti.connectivity(:, :, 1, i);
        end
        W(W < 0) = 0;
        W = threshold_proportional(W, 0.15);
        A = double(W > 0);
        D = squareform(distance_bin(A));
        for j = 1:nrandom % random networks for the normalization (ii.6b)
            B = randmio_und(A, 10);
            Drandom = squareform(distance_bin(B));
            GErandom(i, j) = efficiency_bin(B);
            Lrandom(i, j) = mean(Drandom(Drandom < Inf));
            Crandom(i, j) = mean(clustering_coef_bu(B));
        end
        metrics15(i, 4*d - 3) = efficiency_bin(A)/mean(GErandom(i, :));
        metrics15(i, 4*d - 2) = mean(D(D < Inf))/mean(Lrandom(i, :));
        metrics15(i, 4*d - 1) = mean(clustering_coef_bu(A))/mean(Crandom(i, :));
        [~, metrics15(i, 4*d)] = modularity_und(A);
    end
end
F15 = zeros(8, 3);
p15 = zeros(8, 3);
pperm15 = zeros(8, 2);
for i = 1:8 % same model as for 25%
    T.metric = metrics15(:, i);
    T.totalw = totalw(:, rows4(i));
    lme = fitlme(T, 'metric ~ group*time + age + sex + totalw + (1|subject)');
    a = anova(lme);
    [~, I] = ismember(terms, a.Term);
    F15(i, :) = a.FStat(I);
    p15(i, :) = a.pValue(I);
    [pperm15(i, 1), pperm15(i, 2)] = networkHelpers.lme_perm(lme, a, subjgroup, scansubj, numberOfPermutations);
    sgtitle([metricNames{rows4(i)} ', 15%']);
end

%% table of the 15% check
table_15 = array2table([F15 p15 pperm15], 'RowNames', metricNames(rows4), 'VariableNames', testDescriptions)
save(fullfile(paths.metrics,'network_metrics_sensitivity_15pct.mat'), 'metrics15', 'table_15');

%% NETWORK LESIONING
%% removing one region with a low and one with a high degree, average network of the controls (v.1a)
Acontrols = cat(3, double(Wcontrolsfc > 0), double(Wcontrolssc > 0)); % binary networks, 1 is fc, 2 is sc
lesion = zeros(4, 3);
for d = 1:2 % 1 is fc, 2 is sc
    A = Acontrols(:, :, d);
    C = mean(clustering_coef_bu(A));
    GE = efficiency_bin(A);
    degrees = sum(A, 2);
    [~, I] = sort(degrees);
    low_degree_node = I(5);
    high_degree_node = I(end-5);
    A_node_removed = A;
    A_node_removed(low_degree_node, :) = 0;
    A_node_removed(:, low_degree_node) = 0;
    C_node_removed_low = mean(clustering_coef_bu(A_node_removed));
    GE_node_removed_low = efficiency_bin(A_node_removed);
    A_node_removed = A; % go back to the original network
    A_node_removed(high_degree_node, :) = 0;
    A_node_removed(:, high_degree_node) = 0;
    C_node_removed_high = mean(clustering_coef_bu(A_node_removed));
    GE_node_removed_high = efficiency_bin(A_node_removed);
    lesion(2*d - 1, :) = [C C_node_removed_low C_node_removed_high];
    lesion(2*d, :) = [GE GE_node_removed_low GE_node_removed_high];
end
lesionDescriptions = {'fc clustering', 'fc global efficiency', 'sc clustering', 'sc global efficiency'};
table_lesion = array2table(lesion, 'RowNames', lesionDescriptions, ...
'VariableNames', {'whole network', 'low degree removed', 'high degree removed'})

%% removing each region, average network of the controls (v.1b)
C_node_removed = zeros(n, 2); % columns: fc and sc
GE_node_removed = zeros(n, 2);
rlesion = zeros(2, 2);
lesionlist = cell(14, 2);
figure;
for d = 1:2 % 1 is fc, 2 is sc
    A = Acontrols(:, :, d);
    for i = 1:n
        A_node_removed = A; % go back to the original network every time
        A_node_removed(i, :) = 0;
        A_node_removed(:, i) = 0;
        C_node_removed(i, d) = mean(clustering_coef_bu(A_node_removed));
        GE_node_removed(i, d) = efficiency_bin(A_node_removed);
    end
    subplot(2, 2, d); bar(C_node_removed(:, d)); % value after removal
    title([lesionDescriptions{2*d - 1} ', after removal']); xlabel('removed region');
    subplot(2, 2, d + 2); bar(GE_node_removed(:, d));
    title([lesionDescriptions{2*d} ', after removal']); xlabel('removed region');
    rlesion(d, :) = [corr(GE_node_removed(:, d), sum(A, 2)) corr(GE_node_removed(:, d), betweenness_bin(A)')];
    [~, I] = sort(GE_node_removed(:, d)); % lowest efficiency after removal first
    lesionlist(:, d) = dti.regionDescriptions(I(1:14));
end
rlesion % correlation of the efficiency after removal with degree and betweenness, fc on top
lesionlist % 14 regions with the largest effect on the efficiency, fc and sc

%% removing each region, each scan
C_rem_each = zeros(n,m);
lesioneffect = zeros(m, 4); % average value after removing a region, columns as in lesionDescriptions
for i = 1:m
    Alesion = cat(3, Afc(:, :, i), Asc(:, :, i));
    for d = 1:2 % 1 is fc, 2 is sc
        A = Alesion(:, :, d);
        Cremoved = zeros(n, 1);
        GEremoved = zeros(n, 1);
        for j = 1:n
            A_node_removed = A; % go back to the original network every time
            A_node_removed(j, :) = 0;
            A_node_removed(:, j) = 0;
            Cremoved(j) = mean(clustering_coef_bu(A_node_removed));
            GEremoved(j) = efficiency_bin(A_node_removed);
        end
        lesioneffect(i, 2*d - 1) = mean(Cremoved); % average after removal
        lesioneffect(i, 2*d) = mean(GEremoved);
        if d == 1, C_rem_each(:,i) = Cremoved; end
    end
end

%% mixed model for the lesioning
totalwlesion = [totalSum_fc totalSum_fc totalSum_sc totalSum_sc];
Flesion = zeros(4, 3);
plesion = zeros(4, 3);
ppermlesion = zeros(4, 2);
for i = 1:4 % same model as for the other metrics
    T.metric = lesioneffect(:, i);
    T.totalw = totalwlesion(:, i);
    lme = fitlme(T, 'metric ~ group*time + age + sex + totalw + (1|subject)');
    a = anova(lme);
    [~, I] = ismember(terms, a.Term);
    Flesion(i, :) = a.FStat(I);
    plesion(i, :) = a.pValue(I);
    [ppermlesion(i, 1), ppermlesion(i, 2)] = networkHelpers.lme_perm(lme, a, subjgroup, scansubj, numberOfPermutations);
    sgtitle([lesionDescriptions{i} ', lesioning']);
end
table_lesionstatistics = array2table([Flesion plesion ppermlesion], 'RowNames', lesionDescriptions, 'VariableNames', testDescriptions)
bonferroni = 0.05/4 % 4 tests
save(fullfile(paths.lesioning,'fc_sc_lesioning.mat'), 'table_lesion', 'C_node_removed', 'GE_node_removed', 'rlesion', ...
'lesionlist', 'lesioneffect', 'lesionDescriptions', 'table_lesionstatistics');
regionNames = dti.regionDescriptions;
save(fullfile(paths.lesioning,'fc_sc_lesioning.mat'),'C_rem_each','regionNames','ids','group','session','-append');
fc_lesioning_report();

%% COGNITION AND EMOTION REGULATION
logsize = log(tumorsize(patients1) + 1);
%% network disruption vs scores
K = find(pperm(:, 1) < 0.05 | p(:, 2) < 0.05 | pperm(:, 2) < 0.05)'; % metrics with a group, time or group x time effect
if ~isempty(K)
disruptionDescriptions = metricNames(K)
disruption1 = zeros(numel(patients1), numel(K));
disruption2 = zeros(numel(patients2), numel(K));
for i = 1:numel(K)
    if K(i) < couplingIndex
        s = regstats(metrics(:, K(i)), totalw(:, K(i))); % regress total weight out
    else
        s = regstats(coupling, [totalSum_fc totalSum_sc]);
    end
    x = s.r + mean(metrics(:, K(i)));
    disruption1(:, i) = x(patients1) - mean(x(controls1)); % patients minus average of controls, before surgery
    disruption2(:, i) = x(patients2) - mean(x(controls2)); % same after surgery
end
[r1, p1] = corr(disruption1, scores(patients1, :), 'rows', 'pairwise'); % skips missing scores
[r2, p2] = corr(disruption2, scores(patients2, :), 'rows', 'pairwise');
table_r1 = array2table(r1, 'RowNames', disruptionDescriptions, 'VariableNames', scoreDescriptions) % before surgery
table_p1 = array2table(p1, 'RowNames', disruptionDescriptions, 'VariableNames', scoreDescriptions)
table_r2 = array2table(r2, 'RowNames', disruptionDescriptions, 'VariableNames', scoreDescriptions) % after surgery
table_p2 = array2table(p2, 'RowNames', disruptionDescriptions, 'VariableNames', scoreDescriptions)
bonferroni = 0.05/numel(p1) % number of correlations
save(fullfile(paths.correlations,'cognition_emotion_correlations.mat'), 'scores', 'scoreDescriptions', 'disruption1', 'disruption2', ...
'disruptionDescriptions', 'table_r1', 'table_p1', 'table_r2', 'table_p2');

%% TUMOR SIZE
%% tumor size vs network disruption before surgery
[rsize, psize] = corr(logsize, disruption1);
table_tumorsize = array2table([rsize' psize'], 'RowNames', disruptionDescriptions, 'VariableNames', {'r', 'p'})
bonferroni = 0.05/numel(psize)
save(fullfile(paths.correlations,'tumor_size_correlations.mat'), 'logsize', 'disruption1', 'table_tumorsize');
else
    disruptionDescriptions = {};
    disruption1 = []; disruption2 = []; logsize = [];
    r1 = []; r2 = []; p1 = []; p2 = []; rsize = []; psize = [];
end

%% SC rich-club models and follow-ups at 25% density
T.totalw = totalSum_sc;
[richModels,richPairs,skippedK] = networkHelpers.testStructuralRichClubByDegree(scCurves,T,numberOfPermutations);
save(fullfile(paths.richClub,'sc_rich_club_models_and_posthoc.mat'),'richModels','richPairs','skippedK','scCurves');

%% Self-contained inputs for regenerating the figures and significant report
baselineGroups = {controls1,glioma1,meningioma1};
for g = 1:3
    baselineSC(:,:,g) = mean(dti.connectivity(:,:,1,baselineGroups{g}),4);
    baselineFC(:,:,g) = mean(fmri.connectivity(:,:,1,baselineGroups{g}),4);
end
save(fullfile(paths.intermediate,'network_report_inputs.mat'),'ids','group','session','nscans', ...
    'metrics','table_statistics','table_before','table_after','table_posthoc', ...
    'table_posthocgroup','table_15','table_lesionstatistics','richModels','richPairs', ...
    'scCurves','patients1','patients2','scores','scoreDescriptions','disruptionDescriptions', ...
    'disruption1','disruption2','r1','r2','p1','p2','logsize','rsize','psize','baselineSC','baselineFC');
Structural_Results_Summary
