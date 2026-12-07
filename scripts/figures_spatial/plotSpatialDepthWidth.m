function plotSpatialDepthWidth()
% Plotting function; displays figures without writing files.


%% ============================================================
% PATHS
%% ============================================================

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

procDir = fullfile(projectRoot,'data_processed');


wdFile = fullfile(procDir,'width_depth_clean.mat');
btFile = fullfile(procDir,'bar_thickness_clean.mat');
odFile = fullfile(procDir,'other_depth_clean.mat');

assert(isfile(wdFile),'Missing width_depth_clean.mat');
assert(isfile(btFile),'Missing bar_thickness_clean.mat');
assert(isfile(odFile),'Missing other_depth_clean.mat');

%% ============================================================
% LOAD DATA
%% ============================================================

S = load(wdFile,'WD');
WD = S.WD;

Fill   = WD.depth;
Width  = WD.width;
Modern = WD.modern;

S = load(btFile,'BT');
Bar = S.BT.polygon_fisk;

S = load(odFile,'OD');
Other = S.OD.polygons;

%% ============================================================
% STANDARDIZE FIELD NAMES
%% ============================================================

fillRK = double(Fill.RK_km);
fillH  = double(Fill.channel_fill_m);

barRK = getNumericField(Bar,{'RK_km','rk_km'});
barH  = getNumericField(Bar,{ ...
    'bar_thickness_m', ...
    'channel_belt_thickness_m', ...
    'mean_thickness_m', ...
    'Holo_thick'});

otherRK = getNumericField(Other,{'RK_km','rk_km'});
otherH  = getNumericField(Other,{ ...
    'channel_belt_thickness_m', ...
    'mean_thickness_m', ...
    'Holo_thick'});

widthRK = double(Width.RK_km);
widthM  = double(Width.width_m);

modernRK = double(Modern.RK_km);
modernH  = double(Modern.bankfull_depth_m);
modernW  = double(Modern.channel_width_m);

%% ============================================================
% BASIC FILTERS
%% ============================================================

q = isfinite(fillRK) & isfinite(fillH) & fillH>0;
fillRK = fillRK(q);
fillH  = fillH(q);

q = isfinite(barRK) & isfinite(barH) & barH>0;
barRK = barRK(q);
barH  = barH(q);

q = isfinite(otherRK) & isfinite(otherH) & otherH>0;
otherRK = otherRK(q);
otherH  = otherH(q);

q = isfinite(widthRK) & isfinite(widthM) & widthM>0;
widthRK = widthRK(q);
widthM  = widthM(q);

q = isfinite(modernRK) & isfinite(modernH) & isfinite(modernW);
modernRK = modernRK(q);
modernH  = modernH(q);
modernW  = modernW(q);

%% ============================================================
% RUNNING-WINDOW SETTINGS
%% ============================================================

win_km  = 100;
step_km = 100;
pLo = 5;
pHi = 95;
minN = 3;

[xFill,mFill,~,~] = running_stats_centered_x( ...
    fillRK,fillH,win_km,step_km,pLo,pHi,minN);

[xBar,mBar,~,~] = running_stats_centered_x( ...
    barRK,barH,win_km,step_km,pLo,pHi,minN);

[xOther,mOther,~,~] = running_stats_centered_x( ...
    otherRK,otherH,win_km,step_km,pLo,pHi,minN);

[xW,mW,qloW,qhiW] = running_stats_centered_x( ...
    widthRK,widthM,win_km,step_km,pLo,pHi,minN);

%% ============================================================
% STYLE
%% ============================================================

% Colorblind-friendly palette
cFill  = [0.00 0.45 0.70];
cBar   = [0.90 0.50 0.00];
cOther = [0.00 0.62 0.45];

cHistW = [0.35 0.60 0.78];

cModernPoint = [0.68 0.68 0.68];
cModernLine  = [0.30 0.30 0.30];
cShade       = [0.84 0.84 0.84];

%% ============================================================
% FIGURE
%% ============================================================

fig = figure('Color','w','Position',[100 40 780 930]);

tl = tiledlayout(fig,2,1, ...
    'TileSpacing','compact', ...
    'Padding','compact');

%% ============================================================
% (a) CHANNEL-BELT THICKNESS / DEPTH
%% ============================================================

ax1 = nexttile(tl);
hold(ax1,'on');

% Modern depth: subdued reference
pModernD = scatter(ax1,modernRK,modernH,22,'s', ...
    'MarkerFaceColor',[0.78 0.78 0.78], ...
    'MarkerEdgeColor',[0.50 0.50 0.50], ...
    'MarkerFaceAlpha',0.45, ...
    'MarkerEdgeAlpha',0.65, ...
    'LineWidth',0.55);

[modernRKs,ord] = sort(modernRK);
modernHs = modernH(ord);

% Distance-based 100-km centered moving mean (not 10 data points).
modernH100 = spatial_moving_mean(modernRKs,modernHs,win_km);

pModernDMean = plot(ax1,modernRKs, ...
    modernH100,'-', ...
    'Color',cModernLine, ...
    'LineWidth',1.35);

% Historical archive observations: hollow markers
% FaceColor='none' avoids visual blocking in dense areas.
pFill = scatter(ax1,fillRK,fillH,28,'o', ...
    'MarkerFaceColor','none', ...
    'MarkerEdgeColor',cFill, ...
    'MarkerEdgeAlpha',0.55, ...
    'LineWidth',0.75);

pBar = scatter(ax1,barRK,barH,24,'s', ...
    'MarkerFaceColor','none', ...
    'MarkerEdgeColor',cBar, ...
    'MarkerEdgeAlpha',0.50, ...
    'LineWidth',0.70);

pOther = scatter(ax1,otherRK,otherH,30,'^', ...
    'MarkerFaceColor','none', ...
    'MarkerEdgeColor',cOther, ...
    'MarkerEdgeAlpha',0.48, ...
    'LineWidth',0.70);

% Running averages: opaque and emphasized
pFillMean = plot(ax1,xFill,mFill,'-', ...
    'Color',cFill, ...
    'LineWidth',2.35);

pBarMean = plot(ax1,xBar,mBar,'-', ...
    'Color',cBar, ...
    'LineWidth',2.35);

pOtherMean = plot(ax1,xOther,mOther,'-', ...
    'Color',cOther, ...
    'LineWidth',2.35);

uistack(pFillMean,'top');
uistack(pBarMean,'top');
uistack(pOtherMean,'top');
uistack(pModernDMean,'top');

ylabel(ax1,'Channel-belt thickness, depth (m)');
xlim(ax1,[0 1600]);
ylim(ax1,[0 80]);

legend(ax1, ...
    [pFill,pBar,pOther,pModernD, ...
     pFillMean,pBarMean,pOtherMean,pModernDMean], ...
    {'channel fill','point bar','other channel belt','modern depth', ...
     'fill 100-km mean','bar 100-km mean', ...
     'other 100-km mean','modern 100-km mean'}, ...
    'Location','northeast', ...
    'NumColumns',1, ...
    'Box','off');

text(ax1,0.02,0.96,'(a)', ...
    'Units','normalized', ...
    'FontWeight','bold', ...
    'FontSize',10);

box(ax1,'on');
ax1.Layer = 'top';
ax1.XColor = 'k';
ax1.YColor = 'k';

%% ============================================================
% (b) CHANNEL WIDTH
%% ============================================================

ax2 = nexttile(tl);
hold(ax2,'on');

% Historical Fisk 5-95% distribution envelope
pShadeW = fill(ax2, ...
    [xW;flipud(xW)], ...
    [qloW;flipud(qhiW)], ...
    cShade, ...
    'EdgeColor','none', ...
    'FaceAlpha',0.28);

% Modern width
pModernW = scatter(ax2,modernRK,modernW,24,'s', ...
    'MarkerFaceColor',cModernPoint, ...
    'MarkerEdgeColor',[0.45 0.45 0.45], ...
    'MarkerFaceAlpha',0.65, ...
    'MarkerEdgeAlpha',0.80, ...
    'LineWidth',0.55);

[modernRKs,ord] = sort(modernRK);
modernWs = modernW(ord);

% Same distance-based 100-km window as modern depth and Fisk data.
modernW100 = spatial_moving_mean(modernRKs,modernWs,win_km);

pModernWMean = plot(ax2,modernRKs, ...
    modernW100,'-', ...
    'Color',cModernLine, ...
    'LineWidth',1.35);

% Historical Fisk widths: clearer than v3
pWidth = scatter(ax2,widthRK,widthM,30,'o', ...
    'MarkerFaceColor',cHistW, ...
    'MarkerEdgeColor',cHistW, ...
    'MarkerFaceAlpha',0.55, ...
    'MarkerEdgeAlpha',0.65, ...
    'LineWidth',0.45);

pWidthMean = plot(ax2,xW,mW,'-', ...
    'Color',[0.05 0.20 0.35], ...
    'LineWidth',2.35);

uistack(pShadeW,'bottom');
uistack(pWidthMean,'top');
uistack(pModernWMean,'top');

xlabel(ax2,'River kilometer (RK)');
ylabel(ax2,'Channel width (m)');
xlim(ax2,[0 1600]);

allWidth = [widthM(:);modernW(:);qhiW(:)];
allWidth = allWidth(isfinite(allWidth));

if isempty(allWidth)
    yTopW = 2250;
else
    yTopW = ceil(prctile(allWidth,99)/250)*250;
    yTopW = max(yTopW,2000);
end

ylim(ax2,[0 yTopW]);

legend(ax2, ...
    [pWidth,pWidthMean,pShadeW,pModernW,pModernWMean], ...
    {'Fisk width','Fisk 100-km mean','Fisk 5-95%', ...
     'modern width','modern 100-km mean'}, ...
    'Location','northwest', ...
    'Box','off');

text(ax2,0.02,0.96,'(b)', ...
    'Units','normalized', ...
    'FontWeight','bold', ...
    'FontSize',10);

box(ax2,'on');
ax2.Layer = 'top';
ax2.XColor = 'k';
ax2.YColor = 'k';

%% ============================================================
% COMMON FORMATTING
%% ============================================================

set([ax1 ax2], ...
    'FontName','Arial', ...
    'FontSize',10, ...
    'LineWidth',0.8, ...
    'TickDir','in');

% Tick marks on all four sides, pointing inward
ax1.Box = 'on';
ax2.Box = 'on';

% Only bottom panel shows x tick labels
ax1.XTickLabel = [];

%% ============================================================
% SAVE
%% ============================================================



fprintf('\nDone.\n');

%% ============================================================
% LOCAL FUNCTIONS
%% ============================================================


end

function v = getNumericField(T,candidates)

vars = T.Properties.VariableNames;

for i = 1:numel(candidates)

    idx = find(strcmpi(vars,candidates{i}),1);

    if ~isempty(idx)

        raw = T.(vars{idx});

        if isnumeric(raw)
            v = double(raw);
        else
            v = str2double(string(raw));
        end

        return
    end
end

error('None of these fields found: %s',strjoin(candidates,', '));
end

function [xc,ymean,qLo,qHi] = running_stats_centered_x( ...
    x,y,win_km,step_km,pLo,pHi,minN)

x = x(:);
y = y(:);

ok = isfinite(x) & isfinite(y);
x = x(ok);
y = y(ok);

xmin = min(x);
xmax = max(x);

xc = (xmin:step_km:xmax).';

if isempty(xc)
    xc = xmin;
end

if xc(end)<xmax
    xc = [xc;xmax];
end

ymean = nan(size(xc));
qLo = nan(size(xc));
qHi = nan(size(xc));

halfW = win_km/2;

for i=1:numel(xc)

    x0 = xc(i);

    x1 = max(xmin,x0-halfW);
    x2 = min(xmax,x0+halfW);

    if x1==xmin
        x2 = min(xmax,xmin+win_km);
    elseif x2==xmax
        x1 = max(xmin,xmax-win_km);
    end

    idx = x>=x1 & x<=x2;

    yy = y(idx);
    yy = yy(isfinite(yy));

    if numel(yy)>=minN

        ymean(i) = mean(yy,'omitnan');

        q = prctile(yy,[pLo pHi]);

        qLo(i) = q(1);
        qHi(i) = q(2);
    end
end

keep = isfinite(ymean) & isfinite(qLo) & isfinite(qHi);

xc = xc(keep);
ymean = ymean(keep);
qLo = qLo(keep);
qHi = qHi(keep);
end


function yMean = spatial_moving_mean(x,y,win_km)
% Mean of all observations within +/- win_km/2 of each observed RK.
% Window is defined in river kilometers rather than a fixed point count.
% At data boundaries the available portion of the centered window is used.
x = x(:);
y = y(:);
yMean = nan(size(y));
halfW = win_km/2;
for ii = 1:numel(x)
    inWindow = abs(x-x(ii)) <= halfW & isfinite(y);
    if any(inWindow)
        yMean(ii) = mean(y(inWindow),'omitnan');
    end
end
end
