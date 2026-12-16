function nodeFile = brainnet_hub_visualization()
% Export paired glioma versus control changes in FC hub prevalence for BrainNet Viewer.
paths = networkHelpers.resultFolders();
F = load(fullfile(paths.metrics,'functional_networks.mat'),'ids','group','session','hubsfc');
C = load(fullfile(paths.intermediate,'coordinates.mat'),'coords_control','regions');
ids = string(F.ids(:));
group = string(F.group(:));
session = string(F.session(:));
hubsfc = F.hubsfc;
coords_control = C.coords_control;
regions = string(C.regions(:));
n = size(hubsfc,1);
assert(n == 68 && isequal(size(coords_control),[n 3]) && all(isfinite(coords_control(:))) ...
    && numel(regions)==n && numel(unique(regions))==n,'Check the 68-region coordinate file.');
assert(size(hubsfc,2)==numel(ids) && numel(group)==numel(ids) && numel(session)==numel(ids) ...
    && all(ismember(hubsfc(:),[0 1])),'Expected one binary hub column per scan.');
pre = session == "pre";
post = session == "post";
assert(all(pre | post) && ~any(ismissing(ids)) && numel(unique(ids+"_"+session))==numel(ids), ...
    'Expected one scan per participant and visit.');
[matched,idx] = ismember(ids(post),ids(pre));
preGroups = group(pre);
postGroups = group(post);
assert(all(postGroups(matched)==preGroups(idx(matched))),'Group assignment differs between visits.');

%per each group: ctrl, glioma, how likely is a region to be a hub
both = ismember(ids, ids(post)) & ismember(ids, ids(pre)); % only people with a scan before and after surgery
assert(any(both & group=="control") && any(both & group=="glioma"), ...
    'Both groups need participants with paired scans.');
hubs_indiv = hubsfc; % use hubssc for the structural network
hub_prob_con_pre= mean(hubs_indiv(:, group == "control" & both & pre),  2);
hub_prob_con_post= mean(hubs_indiv(:, group == "control" & both & post), 2);
hub_prob_gli_pre= mean(hubs_indiv(:, group == "glioma" & both & pre),  2);
hub_prob_gli_post= mean(hubs_indiv(:, group == "glioma" & both & post), 2);

% group x time interaction difference map
hub_diff_inter= (hub_prob_gli_post - hub_prob_gli_pre) - (hub_prob_con_post - hub_prob_con_pre);
diff_vals = hub_diff_inter;
min_shift = 0.10; % arbitrary min change in hub prevalence to display

% Signs describe changes in glioma relative to the control group.
node_color = diff_vals; % negative = lost hubs, positive = gained hubs
node_size = zeros(n,1);
keep = abs(diff_vals) >= min_shift;
node_size(keep) = abs(diff_vals(keep)) * 8; % size= magnitude of shift
% abs() strips the minus sign so a -0.40 hub loss and a +0.40 hub gain draw
% the same large sphere, while column 4 (node_color) keeps the +/- sign so
% color tells you the direction (e.g., red = gained, blue = lost).

%node file control
ROIs = coords_control; % x, y, z of each region
nodeFile = fullfile(paths.brainnet,'nodeROIs.node');
[fid,msg] = fopen(nodeFile,'w','n','US-ASCII');
assert(fid>=0,'Cannot open BrainNet output: %s',msg);
closeFile = onCleanup(@() fclose(fid));
for i = 1:n
    fprintf(fid,'%g\t%g\t%g\t%g\t%g\t%s\n',ROIs(i,1),ROIs(i,2), ...
        ROIs(i,3),node_color(i),node_size(i),regions(i));
end
clear closeFile
regional = table(regions,hub_prob_con_pre,hub_prob_con_post,hub_prob_gli_pre, ...
    hub_prob_gli_post,hub_diff_inter,node_size,'VariableNames', ...
    {'Region','ControlPre','ControlPost','GliomaPre','GliomaPost','DifferenceInChange','NodeSize'});
writetable(regional,fullfile(paths.brainnet,'fc_hub_change_glioma_vs_control.csv'));
fprintf('Paired controls: %d, paired glioma: %d. Saved %s\n', ...
    nnz(both & pre & group=="control"),nnz(both & pre & group=="glioma"),nodeFile);
end
