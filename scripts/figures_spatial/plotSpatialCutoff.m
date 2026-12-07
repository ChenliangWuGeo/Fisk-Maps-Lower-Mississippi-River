function plotSpatialCutoff()
% Plotting function; displays figures without writing files.


%% ------------------------------------------------------------------------
% 0. Resolve project paths
% -------------------------------------------------------------------------
thisFile = mfilename('fullpath');

if isempty(thisFile)
    here = pwd;
else
    here = fileparts(thisFile);
end

projectRoot = here;
while ~isfolder(fullfile(projectRoot,'data_processed'))
    parentDir = fileparts(projectRoot);
    if strcmp(parentDir,projectRoot)
        error('Could not locate project root from: %s',here);
    end
    projectRoot = parentDir;
end

matFile = fullfile(projectRoot,'data_processed','cutoff_clean.mat');


assert(isfile(matFile), ...
    'Missing %s. Run calculateCutoffClean_repository.m first.',matFile);

tmp = load(matFile,'C');
C = tmp.C;

assert(isfield(C,'events'),'cutoff_clean.mat is missing C.events.');
E = C.events;

%% ------------------------------------------------------------------------
% 1. Settings
% -------------------------------------------------------------------------
binWidthRK_km = 50;
binWidthNorm  = 0.5;

rawPointSize = 16;
movWindow_km = 200;
movStep_km   = 50;
movMinN      = 4;
pLo          = 25;
pHi          = 75;

blueFill   = [0.66 0.80 0.90];
blueEdge   = [0.14 0.38 0.62];
orangeEdge = [0.84 0.36 0.02];
orangeFill = [0.95 0.78 0.62];
black      = [0.10 0.10 0.10];
grayRaw    = [0.70 0.70 0.70];

%% ------------------------------------------------------------------------
% 2. Select valid spatial events
% -------------------------------------------------------------------------
valid = E.valid_for_spatial_stats & ...
        isfinite(E.RK_km) & ...
        isfinite(E.normalized_cutoff_distance) & ...
        E.normalized_cutoff_distance > 0;

rk = E.RK_km(valid);
nd = E.normalized_cutoff_distance(valid);

fprintf('\nLoaded canonical cutoff data:\n  %s\n',matFile);
fprintf('All cutoff events, Stages 3-19: %d\n',height(E));
fprintf('Valid spatial-stat events:      %d\n\n',nnz(valid));

%% ========================================================================
% FIGURE 1: panels (a) and (b)
% ========================================================================
figAB = figure(307); clf(figAB)
set(figAB,'Color','w','Position',[80 100 1020 450]);

tlAB = tiledlayout(figAB,1,2, ...
    'TileSpacing','compact', ...
    'Padding','compact');

%% ------------------------------------------------------------------------
% (a) Cutoff-location spatial distribution
% -------------------------------------------------------------------------
ax1 = nexttile(tlAB,1); hold(ax1,'on')

xA = rk;

edgeStartA = floor(min(xA)/binWidthRK_km)*binWidthRK_km;
edgeEndA   = ceil(max(xA)/binWidthRK_km)*binWidthRK_km;
edgesA = edgeStartA:binWidthRK_km:edgeEndA;

[countsA,edgesA] = histcounts(xA,edgesA,'Normalization','pdf');

areaXA = repelem(edgesA,2);
areaXA = areaXA(2:end-1);
areaYA = repelem(countsA,2);

fill(ax1,[areaXA fliplr(areaXA)], ...
         [zeros(size(areaYA)) fliplr(areaYA)], ...
         blueFill, ...
         'FaceAlpha',0.25, ...
         'EdgeColor','none');

pHistA = stairs(ax1,edgesA,[countsA countsA(end)], ...
    'Color',blueEdge, ...
    'LineWidth',1.7);

xGridA = linspace(min(xA),max(xA),500);
[fA,xKDE] = ksdensity(xA,xGridA);

pKDEA = plot(ax1,xKDE,fA,'-', ...
    'Color',black, ...
    'LineWidth',2.4);

xlabel(ax1,'River kilometer RK')
ylabel(ax1,'Probability density')

text(ax1,0.03,0.95,'(a)', ...
    'Units','normalized', ...
    'FontWeight','bold')

legend(ax1,[pHistA pKDEA], ...
    {'Histogram','Kernel density'}, ...
    'Box','off', ...
    'Location','northwest')

box(ax1,'off')
set(ax1,'Layer','top','TickDir','out','FontSize',10)

%% ------------------------------------------------------------------------
% (b) Normalized cutoff-distance distribution
% -------------------------------------------------------------------------
ax2 = nexttile(tlAB,2); hold(ax2,'on')

xB = nd;

edgeStartB = floor(min(xB)/binWidthNorm)*binWidthNorm;
edgeEndB   = ceil(max(xB)/binWidthNorm)*binWidthNorm;
edgesB = edgeStartB:binWidthNorm:edgeEndB;

[countsB,edgesB] = histcounts(xB,edgesB,'Normalization','pdf');

areaXB = repelem(edgesB,2);
areaXB = areaXB(2:end-1);
areaYB = repelem(countsB,2);

fill(ax2,[areaXB fliplr(areaXB)], ...
         [zeros(size(areaYB)) fliplr(areaYB)], ...
         orangeFill, ...
         'FaceAlpha',0.18, ...
         'EdgeColor','none');

pHistB = stairs(ax2,edgesB,[countsB countsB(end)], ...
    'Color',orangeEdge, ...
    'LineWidth',1.7);

xGridB = linspace(min(xB),max(xB),500);
[fB,xKDEB] = ksdensity(xB,xGridB);

pKDEB = plot(ax2,xKDEB,fB,'-', ...
    'Color',black, ...
    'LineWidth',2.3);

xlabel(ax2,'Normalized cutoff distance, L_c / B')
ylabel(ax2,'Probability density')

text(ax2,0.03,0.95,'(b)', ...
    'Units','normalized', ...
    'FontWeight','bold')

legend(ax2,[pHistB pKDEB], ...
    {'Histogram','Kernel density'}, ...
    'Box','off', ...
    'Location','northeast')

box(ax2,'off')
set(ax2,'Layer','top','TickDir','out','FontSize',10)

%% ========================================================================
% FIGURE 2: panel (c)
% ========================================================================
figC = figure(308); clf(figC)
set(figC,'Color','w','Position',[120 100 650 500]);

ax3 = axes(figC);
hold(ax3,'on')

pRaw = scatter(ax3,rk,nd,rawPointSize, ...
    'MarkerFaceColor',grayRaw, ...
    'MarkerEdgeColor','none', ...
    'MarkerFaceAlpha',0.32);

rkGrid = (ceil(min(rk)/movStep_km)*movStep_km : ...
          movStep_km : ...
          floor(max(rk)/movStep_km)*movStep_km)';

moveMean = nan(size(rkGrid));
moveLo   = nan(size(rkGrid));
moveHi   = nan(size(rkGrid));
moveN    = zeros(size(rkGrid));

halfW = movWindow_km/2;

for i = 1:numel(rkGrid)

    in = rk >= (rkGrid(i)-halfW) & ...
         rk <= (rkGrid(i)+halfW) & ...
         isfinite(nd);

    vals = nd(in);
    vals = vals(isfinite(vals));

    moveN(i) = numel(vals);

    if moveN(i) >= movMinN
        moveMean(i) = mean(vals,'omitnan');
        moveLo(i)   = prctile(vals,pLo);
        moveHi(i)   = prctile(vals,pHi);
    end
end

good = isfinite(moveMean) & isfinite(moveLo) & isfinite(moveHi);

d = diff([false; good; false]);
segStart = find(d == 1);
segEnd   = find(d == -1) - 1;

pBand = gobjects(0);
pMean = gobjects(0);

for k = 1:numel(segStart)

    ii = segStart(k):segEnd(k);

    hb = fill(ax3, ...
        [rkGrid(ii); flipud(rkGrid(ii))], ...
        [moveLo(ii); flipud(moveHi(ii))], ...
        [0.78 0.78 0.78], ...
        'EdgeColor','none', ...
        'FaceAlpha',0.38);

    hm = plot(ax3,rkGrid(ii),moveMean(ii),'-', ...
        'Color',black, ...
        'LineWidth',2.0);

    if isempty(pBand), pBand = hb; end
    if isempty(pMean), pMean = hm; end
end

uistack(pRaw,'top');

xlabel(ax3,'River kilometer RK')
ylabel(ax3,'Normalized cutoff distance, L_c / W')

text(ax3,0.03,0.95,'(c)', ...
    'Units','normalized', ...
    'FontWeight','bold')

if isempty(pBand)
    pBand = fill(ax3,nan,nan,[0.78 0.78 0.78], ...
        'EdgeColor','none', ...
        'FaceAlpha',0.38);
end

if isempty(pMean)
    pMean = plot(ax3,nan,nan,'-', ...
        'Color',black, ...
        'LineWidth',2.0);
end

legend(ax3,[pRaw pBand pMean], ...
    {'Individual cutoffs', ...
     sprintf('%d-%d%% range',pLo,pHi), ...
     sprintf('%d-km moving mean',movWindow_km)}, ...
    'Box','off', ...
    'Location','northeast')

box(ax3,'off')
set(ax3,'Layer','top','TickDir','out','FontSize',10)

%% ------------------------------------------------------------------------
% 3. Save moving-window summary
% -------------------------------------------------------------------------
movingTable = table( ...
    rkGrid(:), ...
    moveN(:), ...
    moveMean(:), ...
    moveLo(:), ...
    moveHi(:), ...
    'VariableNames',{ ...
    'RK_km', ...
    'sample_count', ...
    'moving_mean_normalized_cutoff_distance', ...
    sprintf('p%d',pLo), ...
    sprintf('p%d',pHi)});


%% ------------------------------------------------------------------------
% 4. Export
% -------------------------------------------------------------------------







fprintf('Plot-only spatial cutoff figures complete.\n');

end
