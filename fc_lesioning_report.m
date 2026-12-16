function out = fc_lesioning_report(outputRoot)
root = fileparts(mfilename('fullpath'));
paths = networkHelpers.resultFolders();
if nargin == 0
    out = paths.lesioning;
    figureDir = paths.figures;
else
    out = outputRoot;
    if ~isfolder(out), mkdir(out); end
    figureDir = out;
end
L = load(fullfile(paths.lesioning,'fc_sc_lesioning.mat'));
if isfield(L,'C_rem_each')
    C_rem_each = L.C_rem_each;
    regions = string(L.regionNames(:));
    scans = L;
else
    scans = load(fullfile(paths.metrics,'functional_networks.mat'),'Afc','ids','group','session');
    bct = getenv('BCT_ROOT');
    if isempty(bct), bct = fullfile(getenv('HOME'),'Desktop','NN','BCT','2019_03_03_BCT'); end
    if isempty(which('clustering_coef_bu')), addpath(bct); end
    centres = readtable(fullfile(fileparts(root),'btc_data','postop',scans.ids(end),'SC','centres.txt'), ...
        'FileType','text','ReadVariableNames',false);
    regions = string(centres.Var1);
    C_rem_each = zeros(size(scans.Afc,1),size(scans.Afc,3));
    for i = 1:size(scans.Afc,3)
        for j = 1:size(scans.Afc,1)
            A = scans.Afc(:,:,i);
            A(j,:) = 0;
            A(:,j) = 0;
            C_rem_each(j,i) = mean(clustering_coef_bu(A));
        end
    end
end
C_rem_mean = L.lesioneffect(:,1);
GE_rem_mean = L.lesioneffect(:,2);
assert(numel(regions)==size(C_rem_each,1) && ...
    all(abs(mean(C_rem_each,1)' - C_rem_mean)<1e-10),'Check FC scan order and region labels.');
group = string(scans.group(:));
visits = ["pre","post"];
groupNames = ["control","glioma","meningioma"];
%what are the regions though?
rankings = table((1:numel(regions))','VariableNames',{'Rank'});
for v = 1:2
    for g = 1:3
        idx = group==groupNames(g) & string(scans.session(:))==visits(v);
        [values,order] = sort(mean(C_rem_each(:,idx),2),'descend');
        key = visits(v)+"_"+groupNames(g);
        rankings.(key+"_index") = order;
        rankings.(key+"_region") = regions(order);
        rankings.(key+"_CC") = values;
    end
end

%% plot
metrics = {C_rem_mean, GE_rem_mean};
titles = {'FC lesioning effect on CC', 'FC lesioning effect on GE'};
groupColors = [0.50 0.50 0.50; ... % control: grey
               0.85 0.33 0.10; ... % glioma: orange
               0.00 0.45 0.74];    % meningioma: blue
fig = figure('Visible','off','Name','FC lesioning','Color','w','Position',[80 80 1050 480]);
layout = tiledlayout(fig,1,2);
summary = table;
for m = 1:2
    ax = nexttile(layout);
    hold(ax,'on')
    for g = 1:3
        mn = zeros(1,2);
        se = zeros(1,2);
        for v = 1:2
            idx = group==groupNames(g) & string(scans.session(:))==visits(v);
            x = metrics{m}(idx);
            n = nnz(isfinite(x));
            mn(v) = mean(x,'omitnan');
            se(v) = std(x,0,'omitnan')/sqrt(n);
            summary = [summary; table(string(L.lesionDescriptions{m}),groupNames(g),visits(v),n,mn(v),se(v), ...
                'VariableNames',{'Metric','Group','Visit','N','Mean','SEM'})];
        end
        errorbar(ax,(1:2)+(g-2)*0.1,mn,se,'-o','Color',groupColors(g,:), ...
            'LineWidth',2,'MarkerFaceColor',groupColors(g,:));
    end
    title(ax,titles{m})
    xlim(ax,[0.5 2.5])
    xticks(ax,1:2)
    xticklabels(ax,{'before','after'})
    ylabel(ax,'Mean after node isolation ± SEM')
end
lg = legend(ax,groupNames,'Orientation','horizontal');
lg.Layout.Tile = 'south';
writetable(rankings,fullfile(out,'fc_lesioning_clustering_rankings.csv'))
writetable(summary,fullfile(out,'fc_lesioning_group_means_sem.csv'))
tests = L.table_lesionstatistics(1:2,:);
writetable(tests,fullfile(out,'fc_lesioning_mixed_models.csv'),'WriteRowNames',true)
disp(tests)
drawnow
pixels = print(fig,'-RGBImage','-r300');
imwrite(pixels,fullfile(figureDir,'fc_lesioning.png'),'png', ...
    'ResolutionUnit','meter','XResolution',11811,'YResolution',11811);
if strcmp(get(groot,'DefaultFigureVisible'),'on')
    set(fig,'Visible','on')
else
    close(fig)
end
fprintf('FC lesioning report saved in %s\n',out)
end
