function plotSpatialSinuositySlope()
% Plotting function; displays figures without writing files.


%% SETTINGS
stageMin = 3;
stageMax = 20;
cohortBreakRK = 700;
rkPlotMax = 1500;    % retain downstream low-RK part when available

pooledSinuWindow_km = 50;
pooledSinuStep_km   = 10;
minN = 5;

fadeSlopeLines = 0.68;     % lightening for slope stage lines
fadeScatter    = 0.22;     % lightening for sinuosity scatter colors

%% PROJECT ROOT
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

dataDir = fullfile(projectRoot,'data_processed');


%% LOAD DATA
sinuFile  = fullfile(dataDir,'sinuosity_clean.mat');
slopeFile = fullfile(dataDir,'bed_slope_clean.mat');

assert(isfile(sinuFile), ...
    'Missing %s. Run calculateSinuosityClean_repository.m first.',sinuFile);
assert(isfile(slopeFile), ...
    'Missing %s. Run calculateBedSlopeClean_repository.m first.',slopeFile);

tmp = load(sinuFile,'S');
Sinu = tmp.S;

tmp = load(slopeFile,'P');
P = tmp.P;

fprintf('Loaded canonical sinuosity:\n  %s\n',sinuFile);
fprintf('Loaded canonical bed slope:\n  %s\n',slopeFile);

%% VALLEY SLOPE FROM THE SAME POLYNOMIAL BACKGROUND AS BED SLOPE
% P.poly.zBackground_m has one column per polynomial order.
% Sv is in km and elevation in m; divide gradient by 1000 for m/m.
polyOrders = double(P.settings.polyOrders(:));
mainOrder = double(P.settings.mainOrder);
mainIdx = find(polyOrders == mainOrder,1);
assert(~isempty(mainIdx),'Main polynomial order not found in settings.');
svValley = double(P.poly.SvGrid_km(:));
rkValley = double(P.poly.RKGrid(:));
zBg = double(P.poly.zBackground_m);
assert(size(zBg,1)==numel(svValley) && size(zBg,2)>=mainIdx, ...
    'Unexpected polynomial background dimensions.');
zValley = zBg(:,mainIdx);
% Positive slope magnitude irrespective of the direction of increasing Sv.
[svValley,sortIdx] = sort(svValley);
rkValley = rkValley(sortIdx);
zValley = zValley(sortIdx);
validValley = isfinite(svValley) & isfinite(rkValley) & isfinite(zValley);
svValley = svValley(validValley);
rkValley = rkValley(validValley);
zValley = zValley(validValley);
assert(numel(svValley)>=3 && all(diff(svValley)>0), ...
    'Not enough valid unique valley coordinates for derivative.');
slopeValley = abs(gradient(zValley,svValley)) / 1000;
fprintf('Valley slope derived from degree-%d polynomial levee background.\n',mainOrder);


%% COLORS
nStage = stageMax-stageMin+1;
batlowMap = batlow_local(256);
xi = linspace(1,size(batlowMap,1),nStage);
cmap = interp1(1:size(batlowMap,1),batlowMap,xi,'linear');

% lighter versions
cmapScatter = cmap*(1-fadeScatter) + ones(size(cmap))*fadeScatter;
cmapLine    = cmap*(1-fadeSlopeLines) + ones(size(cmap))*fadeSlopeLines;

%% COLLECT SINUOSITY DATA
allRKSinu = [];
allSinu = [];
allStageSinu = [];

for i = 1:numel(Sinu.sinuosity)
    stageNo = double(Sinu.sinuosity(i).stage);
    if stageNo < stageMin || stageNo > stageMax, continue; end

    rk = double(Sinu.sinuosity(i).RK(:));
    su = double(Sinu.sinuosity(i).sinuosity(:));

    ok = isfinite(rk) & isfinite(su) & rk <= rkPlotMax & ...
         (stageNo >= 11 | rk >= cohortBreakRK);
    rk = rk(ok);
    su = su(ok);

    if isempty(rk), continue; end

    [rk,ord] = sort(rk);
    su = su(ord);

    allRKSinu = [allRKSinu; rk]; %#ok<AGROW>
    allSinu = [allSinu; su]; %#ok<AGROW>
    allStageSinu = [allStageSinu; stageNo*ones(size(su))]; %#ok<AGROW>
end

%% SINUOSITY: INDEPENDENT POOLED MEANS BY RK/STAGE COHORT
% Critical: compute separately so the centered 50-km windows cannot
% mix Stage 11-20-only coverage with Stage 3-20 coverage near RK 700.
lowSinu = allRKSinu < cohortBreakRK;
highSinu = allRKSinu >= cohortBreakRK;
[xSinuLow,mSinuLow,nSinuLow] = runningMeanCenteredX( ...
    allRKSinu(lowSinu),allSinu(lowSinu), ...
    pooledSinuWindow_km,pooledSinuStep_km,minN);
[xSinuHigh,mSinuHigh,nSinuHigh] = runningMeanCenteredX( ...
    allRKSinu(highSinu),allSinu(highSinu), ...
    pooledSinuWindow_km,pooledSinuStep_km,minN);
xSinuAll = [xSinuLow; xSinuHigh];
mSinuAll = [mSinuLow; mSinuHigh];
nSinuAll = [nSinuLow; nSinuHigh];

%% SLOPE DATA
profiles = P.spatial.profiles;
rkSlope  = double(P.spatial.RKGrid(:));

% low-RK pooled slope should use ONLY stages 11-20
if isfield(P.spatial,'pooledStage11_20_dimensionless')
    slopePoolLow = double(P.spatial.pooledStage11_20_dimensionless(:));
else
    % fallback: compute from profiles if older mat lacks this field
    slopePoolLow = nan(size(rkSlope));
    M = nan(numel(rkSlope),0);
    for i = 1:numel(profiles)
        st = double(profiles(i).stage);
        if st >= 11 && st <= 20
            rk_i = double(profiles(i).RK(:));
            sl_i = double(profiles(i).slope_dimensionless(:));
            vec = nan(size(rkSlope));
            for k = 1:numel(rk_i)
                [d,idx] = min(abs(rkSlope-rk_i(k)));
                if isfinite(d) && d < 1e-6
                    vec(idx) = sl_i(k);
                end
            end
            M(:,end+1) = vec; %#ok<AGROW>
        end
    end
    if ~isempty(M)
        slopePoolLow = mean(M,2,'omitnan');
    end
end

% high-RK pooled slope uses stages 3-20
if isfield(P.spatial,'pooledStage3_20_dimensionless')
    slopePoolHigh = double(P.spatial.pooledStage3_20_dimensionless(:));
else
    error('bed_slope_clean.mat missing P.spatial.pooledStage3_20_dimensionless');
end

lowMaskSlope  = isfinite(rkSlope) & isfinite(slopePoolLow)  & (rkSlope < cohortBreakRK);
highMaskSlope = isfinite(rkSlope) & isfinite(slopePoolHigh) & (rkSlope >= cohortBreakRK);

rkSlopeLow    = rkSlope(lowMaskSlope);
slopePoolLow  = slopePoolLow(lowMaskSlope);

rkSlopeHigh   = rkSlope(highMaskSlope);
slopePoolHigh = slopePoolHigh(highMaskSlope);

%% DISPLAY DOMAIN
rkAll = allRKSinu(isfinite(allRKSinu));
for i = 1:numel(profiles)
    rkTmp = double(profiles(i).RK(:));
    rkAll = [rkAll; rkTmp(isfinite(rkTmp))]; %#ok<AGROW>
end

rkPlotMin = floor(min(rkAll)/50)*50;
% Upper end fixed to the agreed RK 1500 analysis boundary.
rkPlotMax = 1500;

fprintf('\nSpatial display RK domain = %.0f-%.0f km\n',rkPlotMin,rkPlotMax);
fprintf('Sinuosity pooled cohorts: RK < %.0f: stages 11-20; RK >= %.0f: stages 3-20\n',cohortBreakRK,cohortBreakRK);
fprintf('Bed-slope pooled mean cohorts:\n');
fprintf('  RK < %.0f  : Stages 11-20 only\n',cohortBreakRK);
fprintf('  RK >= %.0f : Stages 3-20\n\n',cohortBreakRK);

%% FIGURE
fig = figure('Color','w','Position',[100 60 980 900]);

tl = tiledlayout(2,1,'TileSpacing','compact','Padding','compact');

%% (a) SINUOSITY
ax1 = nexttile(tl,1); hold(ax1,'on')

for i = 1:numel(Sinu.sinuosity)
    stageNo = double(Sinu.sinuosity(i).stage);
    if stageNo < stageMin || stageNo > stageMax, continue; end

    rk = double(Sinu.sinuosity(i).RK(:));
    su = double(Sinu.sinuosity(i).sinuosity(:));

    ok = isfinite(rk) & isfinite(su) & rk <= rkPlotMax & ...
         (stageNo >= 11 | rk >= cohortBreakRK);
    rk = rk(ok);
    su = su(ok);

    if isempty(rk), continue; end

    [rk,ord] = sort(rk);
    su = su(ord);

    ci = stageNo-stageMin+1;

    scatter(ax1,rk,su,18,cmapScatter(ci,:), ...
        'filled', ...
        'MarkerFaceAlpha',0.80, ...
        'MarkerEdgeAlpha',0);
end

pSinuLow = plot(ax1,xSinuLow,mSinuLow,'k:','LineWidth',2.8);
pSinuHigh = plot(ax1,xSinuHigh,mSinuHigh,'k-','LineWidth',2.8);

xline(ax1,cohortBreakRK,':', ...
    'Color',[0.65 0.65 0.65], ...
    'LineWidth',0.9, ...
    'HandleVisibility','off');

ylabel(ax1,'Sinuosity')
xlim(ax1,[rkPlotMin rkPlotMax])
box(ax1,'on')
grid(ax1,'off')
set(ax1,'Layer','top','FontSize',11)

text(ax1,0.015,0.95,'(a)', ...
    'Units','normalized', ...
    'FontWeight','bold', ...
    'FontSize',12)

legend(ax1,[pSinuLow pSinuHigh], ...
    {sprintf('Stages 11-20 pooled mean (RK < %.0f)',cohortBreakRK), ...
     sprintf('Stages 3-20 pooled mean (RK >= %.0f)',cohortBreakRK)}, ...
    'Location','northeast','Box','off','FontSize',9, ...
    'Interpreter','none');

%% (b) BED SLOPE
ax2 = nexttile(tl,2); hold(ax2,'on')

for i = 1:numel(profiles)
    stageNo = double(profiles(i).stage);
    if stageNo < stageMin || stageNo > stageMax, continue; end

    rk = double(profiles(i).RK(:));
    sl = double(profiles(i).slope_dimensionless(:));

    ok = isfinite(rk) & isfinite(sl);
    rk = rk(ok);
    sl = sl(ok);

    if isempty(rk), continue; end

    % IMPORTANT:
    % For stage 10 and earlier, do NOT show RK < 700 because slope there
    % relies on modern valley elevation and is considered unreliable.
    if stageNo <= 10
        keep = rk >= cohortBreakRK;
        rk = rk(keep);
        sl = sl(keep);
    end

    if isempty(rk), continue; end

    [rk,ord] = sort(rk);
    sl = sl(ord);

    ci = stageNo-stageMin+1;

    plot(ax2,rk,sl*1e5,'-', ...
        'Color',cmapLine(ci,:), ...
        'LineWidth',0.9);
end

pSlopeLow = plot(ax2,rkSlopeLow,slopePoolLow*1e5, ...
    ':','Color',[0 0 0],'LineWidth',2.8);

pSlopeHigh = plot(ax2,rkSlopeHigh,slopePoolHigh*1e5, ...
    '-','Color',[0 0 0],'LineWidth',2.8);

% Slope of polynomial background elevation vs valley distance.
pValley = plot(ax2,rkValley,slopeValley*1e5,'--', ...
    'Color',[0.35 0.35 0.35],'LineWidth',2.1);

xline(ax2,cohortBreakRK,':', ...
    'Color',[0.65 0.65 0.65], ...
    'LineWidth',0.9, ...
    'HandleVisibility','off');

xlabel(ax2,'River Kilometer (RK)')
ylabel(ax2,'Reconstructed bed slope (\times10^{-5})')
xlim(ax2,[rkPlotMin rkPlotMax])
box(ax2,'on')
grid(ax2,'off')
set(ax2,'Layer','top','FontSize',11)

text(ax2,0.015,0.95,'(b)', ...
    'Units','normalized', ...
    'FontWeight','bold', ...
    'FontSize',12)

legend(ax2,[pSlopeLow pSlopeHigh pValley], ...
    {sprintf('Stages 11-20 pooled mean (RK < %.0f)',cohortBreakRK), ...
     sprintf('Stages 3-20 pooled mean (RK >= %.0f)',cohortBreakRK), ...
     'Valley slope'}, ...
    'Location','southeast','Box','off','FontSize',9, ...
    'Interpreter','none');

%% STAGE COLORBAR (TITLE, NOT LABEL)
colormap(fig,batlowMap)
clim(ax1,[stageMin stageMax])
clim(ax2,[stageMin stageMax])

cb = colorbar(ax2,'north');
cb.Orientation = 'horizontal';
cb.Ticks = [3 6 9 12 15 18 20];
cb.FontSize = 10;
cb.Units = 'normalized';
cb.Position = [0.13 0.30 0.24 0.018];

% Use title instead of label
try
    cb.Label.String = '';
catch
end
try
    title(cb,'Fisk stage');
catch
    % older versions: fallback to label if title unsupported
    cb.Label.String = 'Fisk stage';
end

%% SAVE
spatialMorphologyClean = struct();

spatialMorphologyClean.displayRK_km = [rkPlotMin rkPlotMax];
spatialMorphologyClean.cohortBreakRK_km = cohortBreakRK;

spatialMorphologyClean.sinuosity.lowRK.cohortStages = [11 20];
spatialMorphologyClean.sinuosity.lowRK.RK_km = xSinuLow;
spatialMorphologyClean.sinuosity.lowRK.mean = mSinuLow;
spatialMorphologyClean.sinuosity.lowRK.N = nSinuLow;
spatialMorphologyClean.sinuosity.highRK.cohortStages = [3 20];
spatialMorphologyClean.sinuosity.highRK.RK_km = xSinuHigh;
spatialMorphologyClean.sinuosity.highRK.mean = mSinuHigh;
spatialMorphologyClean.sinuosity.highRK.N = nSinuHigh;

spatialMorphologyClean.bedSlope.lowRK.cohortStages = [11 20];
spatialMorphologyClean.bedSlope.lowRK.RK_km = rkSlopeLow;
spatialMorphologyClean.bedSlope.lowRK.mean_dimensionless = slopePoolLow;

spatialMorphologyClean.bedSlope.highRK.cohortStages = [3 20];
spatialMorphologyClean.bedSlope.highRK.RK_km = rkSlopeHigh;
spatialMorphologyClean.bedSlope.highRK.mean_dimensionless = slopePoolHigh;

spatialMorphologyClean.valleySlope.RK_km = rkValley;
spatialMorphologyClean.valleySlope.slope_dimensionless = slopeValley;
spatialMorphologyClean.valleySlope.polynomial_order = mainOrder;


axs = findall(fig,'Type','axes');
for i = 1:numel(axs)
    try
        axs(i).Toolbar.Visible = 'off';
    catch
    end
end

%% LOCAL FUNCTIONS

end

function [xc,ymean,n] = runningMeanCenteredX(x,y,win_km,step_km,minN)

x = x(:);
y = y(:);

ok = isfinite(x) & isfinite(y);
x = x(ok);
y = y(ok);

if isempty(x)
    xc = [];
    ymean = [];
    n = [];
    return
end

halfW = win_km/2;

xmin = min(x);
xmax = max(x);

xStart = ceil((xmin+halfW)/step_km)*step_km;
xEnd   = floor((xmax-halfW)/step_km)*step_km;

if xStart > xEnd
    xc = [];
    ymean = [];
    n = [];
    return
end

xc = (xStart:step_km:xEnd)';
ymean = nan(size(xc));
n = zeros(size(xc));

for i = 1:numel(xc)
    in = x >= xc(i)-halfW & x <= xc(i)+halfW;

    yy = y(in);
    yy = yy(isfinite(yy));

    n(i) = numel(yy);

    if n(i) >= minN
        ymean(i) = mean(yy,'omitnan');
    end
end

keep = isfinite(ymean);
xc = xc(keep);
ymean = ymean(keep);
n = n(keep);
end

function cmap = batlow_local(n)

if nargin < 1
    n = 256;
end

anchors = [ ...
    0.005 0.098 0.350
    0.055 0.145 0.420
    0.115 0.191 0.474
    0.170 0.239 0.500
    0.215 0.292 0.493
    0.245 0.349 0.458
    0.270 0.408 0.410
    0.310 0.468 0.352
    0.375 0.528 0.293
    0.465 0.588 0.242
    0.575 0.646 0.211
    0.690 0.699 0.207
    0.800 0.747 0.235
    0.890 0.794 0.300
    0.952 0.842 0.405
    0.982 0.891 0.548
    0.991 0.939 0.705];

x0 = linspace(0,1,size(anchors,1));
x  = linspace(0,1,n);

cmap = interp1(x0,anchors,x,'pchip');
cmap = max(0,min(1,cmap));
end
