function Structural_Results_Summary(mode)
% Use Structural_Results_Summary('pairedFC') to export only the paired FC figure.
if nargin == 0, mode = 'all'; end
mode = validatestring(mode,{'all','pairedFC'});
% Run independently from the saved inputs or at the end of network_analysis.
paths = networkHelpers.resultFolders();
S = load(fullfile(paths.intermediate,'network_report_inputs.mat'));
out = paths.figures;
alpha = 0.05;
groups = ["control","glioma","meningioma"];
colors = [0.4 0.4 0.4; 0.85 0.33 0.1; 0 0.45 0.74]; % grey, orange, blue
names = string(S.table_statistics.Properties.RowNames);
R = S.richModels;
curveModels = modelRows(R.Metric,R.K,R.GroupPermutationP,R.InteractionPermutationP);
models = [scalarModels(S.table_statistics); curveModels];
models.DensityPercent = repmat(25,height(models),1); 
sensitivity = scalarModels(S.table_15);
sensitivity.DensityPercent = repmat(15,height(sensitivity),1);
lesions = scalarModels(S.table_lesionstatistics);
lesions.Analysis(:) = "Lesioning";
lesions.DensityPercent = repmat(25,height(lesions),1);
models = [models;sensitivity;lesions];
nominal = models(models.PermutationP < alpha,:);
pre = S.session == "pre";
[paired,postIndex] = ismember(S.ids(pre),S.ids(~pre));
baselineGroups = S.group(pre);
pairs = S.richPairs;
for j = 1:numel(names)
    metric = names(j);
    baseline = S.metrics(pre,j);
    if ismember(metric,string(S.table_posthocgroup.Properties.RowNames))
        prob = S.table_posthocgroup{char(metric),:};
        pairs = [pairs;networkHelpers.buildPairwiseComparisons(metric,NaN,"Baseline",baseline,baselineGroups,prob,[])];
    end
    if ismember(metric,string(S.table_posthoc.Properties.RowNames))
        prob = S.table_posthoc{char(metric),7:9};
        followup = S.metrics(~pre,j);
        delta = followup(postIndex(paired))-baseline(paired);
        pairs = [pairs;networkHelpers.buildPairwiseComparisons(metric,NaN,"Paired change",delta,baselineGroups(paired),prob,[])];
        within = S.table_posthoc{char(metric),10:12}.';
        desc = nan(3,4);
        for g = 1:3
            x = delta(baselineGroups(paired)==groups(g));
            desc(g,[1 3]) = [mean(x),numel(x)];
        end
        rows = networkHelpers.buildResultsTable(repmat("Post-hoc",3,1),repmat(metric,3,1),nan(3,1), ...
            repmat("Within-group change",3,1),groups.',within,desc);
        rows.BonferroniN(:) = 3;
        rows.BonferroniP = min(1,3*within);
        pairs = [pairs;rows];
    end
end
corrected = pairs(pairs.BonferroniP < alpha,:);
corrected.DensityPercent = repmat(25,height(corrected),1);
%% small figure for the paper: functional modularity and number of hubs
[found,ks] = ismember(["fc modularity","fc number of hubs"],names); % fc modularity, fc number of hubs
if all(found)
    before = S.metrics(pre,ks);
    after = S.metrics(~pre,ks);
    plotPairedFC(before(paired,:),after(postIndex(paired),:),baselineGroups(paired), ...
        names(ks),groups,colors,out,corrected);
end
if strcmp(mode,'pairedFC'), return; end
findings = [nominal; corrected];
richClubComparison = richClubPairwiseSummary(corrected,alpha);
disp(findings)
writetable(findings,fullfile(paths.summary,'nominal_models_and_adjusted_posthoc.txt'),'Delimiter','tab');
writetable(richClubComparison,fullfile(paths.richClub,'sc_rich_club_significant_pairwise_comparisons.txt'),'Delimiter','tab');
save(fullfile(paths.summary,'nominal_models_and_adjusted_posthoc.mat'),'findings','richClubComparison');
fprintf('Nominal models p < .05, post-hocs adjusted across 3 comparisons. Saved in %s\n',paths.summary);

% Select scalar panels by the full-precision group and interaction tests.
selected = any(S.table_statistics{:,7:8} < alpha,2);
%% PLOTS
%% change per group, functional metrics
plotGrid(S,corrected,find(selected & startsWith(names,"fc ")),colors,groups,'Functional metrics','fc_selected_network_metrics',out);
%% change per group, structural metrics and coupling
plotGrid(S,corrected,find(selected & ~startsWith(names,"fc ")),colors,groups,'Structural metrics and coupling','sc_selected_network_metrics',out);
plotRichClub(S,S.scCurves,curveModels,corrected,groups,colors,alpha,out);
plotRichClubPairwise(richClubComparison,groups,colors,alpha,out);
plotCorrelations(S,colors,alpha,out,paths.correlations);
end

function plotPairedFC(before,after,group,metricNames,grps,colors,out,corrected)
fig = figure('Name','Paired functional metrics','Color','w','Position',[50 50 640 385]);
layout = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
hits = corrected(corrected.Effect=="Paired change" & ...
    corrected.Comparison=="Glioma vs. control" & ismember(corrected.Metric,metricNames),:);
panelTitles = ["FC modularity","FC number of hubs"];
% Stars link each panel to its post-hoc result in the caption.
notes = strings(1,2);
shift = [-0.1 0 0.1];
for panel = 1:2
    ax = nexttile(layout);
    hold(ax,'on')
    h = gobjects(1,3);
    for g = 1:3
        keep = group == grps(g) & isfinite(before(:,panel)) & isfinite(after(:,panel));
        if ~any(keep), continue; end
        vals = [before(keep,panel),after(keep,panel)];
        x = [1 2] + shift(g);
        plot(ax,x,vals.', '-', 'Color',[colors(g,:) 0.3],'HandleVisibility','off')
        se = std(vals,0,1)/sqrt(size(vals,1));
        h(g) = errorbar(ax,x,mean(vals,1),se,'-o','Color',colors(g,:), ...
            'LineWidth',2,'MarkerFaceColor',colors(g,:));
    end
    xlim(ax,[0.6 2.4])
    xticks(ax,[1 2])
    xticklabels(ax,{'before','after'})
    title(ax,panelTitles(panel),'FontSize',13)
    if panel == 2
        limits = ylim(ax);
        yticks(ax,ceil(limits(1)):floor(limits(2)))
    end
    hit = hits.Metric == metricNames(panel);
    if any(hit)
        limits = ylim(ax);
        ylim(ax,[limits(1),limits(2)+0.15*diff(limits)])
        marker = repmat('*',1,panel);
        notes(panel) = sprintf('%s %s (adjusted p = %.3f)',marker,panelTitles(panel),hits.BonferroniP(hit));
        text(ax,0.5,0.937,marker,'Interpreter','none','Color',colors(2,:), ...
            'Units','normalized','HorizontalAlignment','center', ...
            'VerticalAlignment','middle','FontSize',19,'FontWeight','bold')
    end
end
shown = isgraphics(h);
if any(shown)
    lg = legend(ax,h(shown),grps(shown),'Orientation','horizontal');
    lg.Layout.Tile = 'south';
end
if ~isempty(hits)
    xlabel(layout,{'Glioma vs. control difference in change, Bonferroni-adjusted across three pairs', ...
        char(strjoin(notes(notes~=""),'      '))}, ...
        'Interpreter','none','FontSize',10,'FontWeight','normal')
end
savePlot(fig,out,"fc_modularity_and_hubs_paired")
end

function rows = scalarModels(T)
rows = modelRows(string(T.Properties.RowNames),nan(height(T),1),T{:,7},T{:,8});
end

function rows = modelRows(metric,k,groupP,interactionP)
n = numel(metric);
rows = networkHelpers.buildResultsTable(repmat("Mixed model",2*n,1), repmat(metric(:),2,1), ...
    repmat(k(:),2,1), [repmat("Group",n,1); repmat("Group × session",n,1)], ...
    strings(2*n,1), [groupP; interactionP], nan(2*n,4));
end

function plotRichClub(T,curves,models,findings,groups,colors,alpha,out)
isPre = T.session == "pre";
isPost = T.session == "post";
[matched,preRow] = ismember(string(T.ids(isPost)),string(T.ids(isPre)));
preGroup = string(T.group(isPre));
postGroup = string(T.group(isPost));
graphMetrics = ["Binary rich club","Weighted rich club"];
panelNames = ["Baseline", "Follow-up", "Paired change (post − pre)"];

for graph = 1:2
    name = graphMetrics(graph);

    tested = models(models.Metric == name,:);
    significantPairs = findings(findings.Metric == name,:);
    maxK = size(curves,2);
    if ~any(tested.PermutationP < alpha)
        continue
    end
    k = 1:maxK;
    preValues = curves(isPre,k,graph);
    postValues = curves(isPost,k,graph);
    values = {preValues, postValues, ...
        postValues(matched,:) - preValues(preRow(matched),:)};
    panelGroups = {preGroup, postGroup, postGroup(matched)};

    fig = figure('Name',char(name),'NumberTitle','off','Color','w', ...
        'Position',[80 100 1300 480]);
    layout = tiledlayout(fig,1,3,'TileSpacing','loose','Padding','compact');
    note = sprintf('Mean ± SEM  |  Purple lines mark post-hoc p < %.2f/3',alpha);
    title(layout,{char(name + " · 25% density"),note},'FontSize',18);
    xlabel(layout,"Degree threshold k");
    axesList = gobjects(1,3);
    for panel = 1:3
        ax = nexttile(layout);
        axesList(panel) = ax;
        hold(ax,'on')
        styleAxes(ax)
        for g = 1:numel(groups)
            x = values{panel}(panelGroups{panel} == groups(g),:);
            avg = mean(x,1,'omitnan');
            sem = std(x,0,1,'omitnan') ./ sqrt(sum(isfinite(x),1));
            plot(ax,k,avg,'Color',colors(g,:),'LineWidth',2,'DisplayName',groups(g));
            errorbar(ax,k,avg,sem,'LineStyle','none','Marker','none','CapSize',0, ...
                'Color',0.55 + 0.45*colors(g,:),'HandleVisibility','off');
        end
        if panel == 3
            yline(ax,0,':','HandleVisibility','off');
            markK = unique(significantPairs.K(significantPairs.Effect == "Paired change"));
            ylabel(ax,"Change in normalized coefficient");
        else
            yline(ax,1,':','HandleVisibility','off');
            markK = [];
            if panel == 1
                markK = unique(significantPairs.K(significantPairs.Effect == "Baseline"));
            end
            ylabel(ax,"Normalized coefficient");
        end
        for cut = markK.'
            xline(ax,cut,'--','Color',[0.38 0.26 0.53], ...
                'LineWidth',1.25,'HandleVisibility','off');
        end
        xlim(ax,[0.5 maxK+0.5]);
        if panel ~= 2 && isempty(markK)
            title(ax,{char(panelNames(panel)),'No pairwise post-hoc comparison passed'});
        else
            title(ax,panelNames(panel));
        end
    end
    combinedLimits = [min(axesList(1).YLim(1),axesList(2).YLim(1)), ...
        max(axesList(1).YLim(2),axesList(2).YLim(2))];
    ylim(axesList(1),combinedLimits)
    ylim(axesList(2),combinedLimits)
    lgd = legend(axesList(1),'Orientation','horizontal');
    lgd.Layout.Tile = 'south';
    savePlot(fig,out,"sc_" + name);
end
end
function comparison = richClubPairwiseSummary(results,alpha)
isRichClubPosthoc = results.Analysis == "Post-hoc" & ismember(results.Metric,["Binary rich club","Weighted rich club"]);
comparison = results(isRichClubPosthoc, ...
    {'Metric','K','Effect','Comparison','MeanFirst','MeanSecond','PermutationP','BonferroniP'});
difference = comparison.MeanFirst - comparison.MeanSecond;
first = extractBefore(comparison.Comparison," vs. ");
second = extractAfter(comparison.Comparison," vs. ");
higher = repmat("Equal",height(comparison),1);
higher(difference > 0) = first(difference > 0);
higher(difference < 0) = second(difference < 0);
higher(~isfinite(difference)) = "Unavailable";

comparison.FirstMinusSecond = difference;
comparison.HigherMeanGroup = higher;
comparison.PassesBonferroni = comparison.BonferroniP < alpha;
end

function plotRichClubPairwise(comparison,groups,colors,alpha,out)
for effect = ["Baseline","Paired change"]
    rows = comparison(comparison.Effect == effect & ...
        isfinite(comparison.MeanFirst) & isfinite(comparison.MeanSecond),:);
    if isempty(rows)
        continue
    end
    rows = sortrows(rows,{'Metric','K'});
    [~,firstGroup] = ismember(lower(extractBefore(rows.Comparison," vs. ")),groups);
    [~,secondGroup] = ismember(lower(extractAfter(rows.Comparison," vs. ")),groups);
    labels = rows.Metric + " | k = " + rows.K + " | " + rows.Comparison;
    labels(rows.PassesBonferroni) = labels(rows.PassesBonferroni) + " ★";

    fig = figure('Name',char("Rich-club comparisons | " + effect), ...
        'NumberTitle','off','Color','w','Position',[80 80 1250 max(440,30*height(rows)+200)]);
    ax = axes('Parent',fig,'Position',[0.38 0.16 0.57 0.62]);
    hold(ax,'on')
    styleAxes(ax)
    if effect == "Baseline"
        xline(ax,1,':','Random-reference mean','HandleVisibility','off');
        xlabel(ax,'Mean normalized rich-club coefficient')
    else
        xline(ax,0,':','No change','HandleVisibility','off');
        xlabel(ax,'Mean paired change (post − pre)')
    end

    for i = 1:height(rows)
        plot(ax,[rows.MeanFirst(i),rows.MeanSecond(i)],[i i],'-', ...
            'Color',[0.74 0.74 0.74],'LineWidth',2,'HandleVisibility','off');
        scatter(ax,rows.MeanFirst(i),i,50,colors(firstGroup(i),:),'filled', ...
            'HandleVisibility','off');
        scatter(ax,rows.MeanSecond(i),i,50,colors(secondGroup(i),:),'filled', ...
            'HandleVisibility','off');
    end
    for g = 1:numel(groups)
        scatter(ax,NaN,NaN,50,colors(g,:),'filled','DisplayName',groups(g));
    end
    yticks(ax,1:height(rows))
    yticklabels(ax,labels)
    ylim(ax,[0.5 height(rows)+0.5])
    ax.YDir = 'reverse';
    ax.TickLabelInterpreter = 'none';
    title(ax,["Rich club · " + effect + " · 25% density"; ...
        "★ Adjusted p < " + alpha],'FontSize',18)
    legend(ax,'Location','southoutside','Orientation','horizontal')
    savePlot(fig,out,"sc_rich_club_" + effect + "_comparisons");
end
end

function styleAxes(ax)
ax.Box = 'off';
ax.TickDir = 'out';
ax.FontSize = 11;
ax.YGrid = 'on';
ax.GridAlpha = 0.15;
end

function plotGrid(S,corrected,indices,colors,groups,label,fileLabel,out)
if isempty(indices), return, end
cols = min(3,ceil(sqrt(numel(indices))));
fig = figure('Name',label,'Color','w','Position',[60 60 max(620,520*cols) 420*ceil(numel(indices)/cols)+50]);
layout = tiledlayout(fig,ceil(numel(indices)/cols),cols);
for j = indices(:).'
    ax = nexttile(layout);
    hold(ax,'on')
    for g = 1:3
        mn = [S.table_before{j,2*g-1},S.table_after{j,2*g-1}]; % mean before and after
        se = [S.table_before{j,2*g},S.table_after{j,2*g}]./sqrt(S.nscans(:,g).'); % standard error
        for t = 1:2
            visits = ["pre","post"];
            points = S.metrics(S.session==visits(t) & S.group==groups(g),j);
            jitter = linspace(-0.035,0.035,numel(points));
            scatter(ax,t+(g-2)*0.1+jitter(:),points,14,colors(g,:),'filled', ...
                'MarkerFaceAlpha',0.35,'HandleVisibility','off')
        end
        errorbar(ax,(1:2)+(g-2)*0.1,mn,se,'-o','Color',colors(g,:), ...
            'LineWidth',2,'MarkerFaceColor',colors(g,:),'DisplayName',groups(g));
    end
    name = string(S.table_before.Properties.RowNames{j});
    sig = corrected(corrected.Metric==name,:);
    labels = sig.Effect + " • " + sig.Comparison + " (adj. p = " + compose("%.3g",sig.BonferroniP) + ")";
    title(ax,[name; labels],'FontSize',10)
    xlim(ax,[0.5 2.5])
    xticks(ax,1:2)
    xticklabels(ax,{'Before','After'})
end
lgd = legend(ax,'Orientation','horizontal');
lgd.Layout.Tile = 'south';
title(layout,{label,'Mean ± SEM, all available scans'},'FontSize',14)
savePlot(fig,out,fileLabel)
end

function plotCorrelations(S,colors,alpha,out,correlationDir)
% Only show significant individual correlations. Keep the two visits labelled.
visits = ["Before","After"];
patients = {S.patients1,S.patients2};
disruption = {S.disruption1,S.disruption2};
rs = {S.r1,S.r2};
ps = {S.p1,S.p2};
stats = table('Size',[0 5],'VariableTypes',{'string','string','string','double','double'}, ...
    'VariableNames',{'Metric','Visit','Outcome','R','P'});
%% scatter plots: network disruption vs cognition and emotion regulation scores
for i = 1:numel(S.disruptionDescriptions) % each metric
    name = string(S.disruptionDescriptions{i});
    mask = [S.p1(i,:);S.p2(i,:)] < alpha;
    if ~any(mask(:)), continue, end
    [fig,layout] = panels(name,nnz(mask));
    for t = 1:2
        for j = find(mask(t,:)) % each score
            r = rs{t}(i,j);
            pv = ps{t}(i,j);
            score = string(S.scoreDescriptions{j});
            stats(end+1,:) = {name,visits(t),score,r,pv};
            patientPlot(nexttile(layout),disruption{t}(:,i),S.scores(patients{t},j), ...
                S.group(patients{t}),colors,visits(t),name,score,r,pv)
        end
    end
    savePlot(fig,out,"behavioral_scores_vs_"+name)
end
%% scatter plots: tumor size vs network disruption before surgery
hits = find(S.psize < alpha);
if ~isempty(hits)
    [fig,layout] = panels("Tumor size before surgery",numel(hits));
    for i = hits(:).'
        name = string(S.disruptionDescriptions{i});
        stats(end+1,:) = {name,"Before","Log tumor size",S.rsize(i),S.psize(i)};
        patientPlot(nexttile(layout),S.logsize(:),S.disruption1(:,i), ...
            S.group(S.patients1),colors,name,"Log tumor size","Relative to controls",S.rsize(i),S.psize(i))
    end
    savePlot(fig,out,"tumor_size")
end
%% correlation plot: structural and functional connectivity, average network per group before surgery
% As in the annotated plot, these correlations are over connected edges.
% Within-network edges share nodes. Treat the p-values as descriptive only.
groups = ["Control","Glioma","Meningioma"];
edges = cell(3,2);
for g = 1:3
    W = S.baselineSC(:,:,g); % average number of streamlines
    F = S.baselineFC(:,:,g); % average fc
    keep = triu(W>0 & isfinite(F),1); % structurally connected pairs, each pair once
    edges{g,1} = log(W(keep)+1);
    edges{g,2} = F(keep);
    [r,pv] = corr(edges{g,1},edges{g,2});
    if pv < alpha
        stats(end+1,:) = {groups(g),"Before","SC vs FC (edges, descriptive)",r,pv};
    end
end
hits = find(stats.Outcome=="SC vs FC (edges, descriptive)");
if ~isempty(hits)
    [fig,layout] = panels("Baseline SC vs FC by edge (descriptive)",numel(hits));
    for j = hits(:).'
        g = find(groups==stats.Metric(j));
        ax = nexttile(layout);
        plot(ax,edges{g,1},edges{g,2},'.','Color',colors(g,:))
        set(lsline(ax),'LineWidth',2)
        axis(ax,'square')
        title(ax,sprintf('%s, r = %.2g',groups(g),stats.R(j)))
        xlabel(ax,'Log number of streamlines')
        ylabel(ax,'Functional connectivity')
    end
    savePlot(fig,out,"baseline_sc_fc_edge_correlations")
end
writetable(stats,fullfile(correlationDir,'nominal_correlations_p_lt_05.txt'),'Delimiter','tab');
end

function [fig,layout] = panels(label,n)
cols = min(3,n);
fig = figure('Name',char(label),'Color','w','Position',[60 60 440*cols 380*ceil(n/cols)]);
layout = tiledlayout(fig,ceil(n/cols),cols);
title(layout,label)
end

function patientPlot(ax,x,y,group,colors,label,xLabel,yLabel,r,pv)
ok = isfinite(x) & isfinite(y); % skip missing scores, as corr does with 'pairwise'
hold(ax,'on')
gli = group=="glioma";
plot(ax,x(gli & ok),y(gli & ok),'o','Color',colors(2,:)) % glioma
plot(ax,x(~gli & ok),y(~gli & ok),'s','Color',colors(3,:)) % meningioma
if numel(unique(x(ok))) >= 2
    fitX = [min(x(ok)),max(x(ok))];
    plot(ax,fitX,polyval(polyfit(x(ok),y(ok),1),fitX),'k-','LineWidth',2,'HandleVisibility','off') % straight line through all patients
end
title(ax,sprintf('%s | r = %.2g, p = %.3g',label,r,pv))
xlabel(ax,xLabel)
ylabel(ax,yLabel)
legend(ax,{'Glioma','Meningioma'},'Location','best')
end

function savePlot(fig,out,label)
file = regexprep(lower(string(label)),'[^a-z0-9]+','_') + ".png";
path = fullfile(out,file);
drawnow
pixels = print(fig,'-RGBImage','-r300');
imwrite(pixels,path,'png','ResolutionUnit','meter','XResolution',11811,'YResolution',11811); % save for the report
assert(isfile(path),'Missing plot %s',path);
end
