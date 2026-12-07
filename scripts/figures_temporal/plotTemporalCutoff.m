function plotTemporalCutoff()
% Plotting function; displays figures without writing files.


%% ================= SETTINGS =================
projectRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
if isempty(projectRoot)
    projectRoot = pwd;
end

matFile = fullfile(projectRoot,'data_processed','cutoff_clean.mat');


rkMin = 600;
rkMax = 1400;
riverLen_km = rkMax - rkMin;

% Natural stages 3–18; engineered stage 19
naturalStages = (3:18)';
naturalAge    = [350;450;550;650;750;850;950;1050;1150;1250;1350;1450;1550;1650;1765;1820];
engStage      = 19;
engAge        = 1880;

allStages = (3:19)';
allAges   = [naturalAge; engAge];

% Engineered interval duration follows prior workflow:
% Stage 19 stored event interval = AD 1880–1944
engStart = 1880;
engEnd   = 1944;
engDuration_yr = engEnd - engStart;

figWidth_cm  = 18.0;
figHeight_cm = 9.4;

colLine  = [0.15 0.15 0.15];
colShade = [0.82 0.82 0.82];

% Fixed axes
xLim = [320 1895];
xTickBottom = allAges;

freqYLim  = [0 4.2];
freqYTick = 0:1:4;

% normalized-distance y-limits will be determined from mean ±1 SD
% after the data are summarized, so the shading is never clipped.
normYLim  = [];
normYTick = [];

%% ================= LOAD DATA =================
assert(exist(matFile,'file')==2, 'Cannot find %s', matFile);
S = load(matFile);
T = findCutoffTable(S);

stageVar = findVar(T,["stage","stage_num","fisk_stage","Stage","StageNum"]);
rkVar    = findVar(T,["RK_km","rk_km","RK","rk","river_km","RiverKm"]);
normVar  = findVar(T,["normalized_cutoff_distance","normalized_distance", ...
                      "cutoff_distance_normalized","normalizedCutoffDistance"]);

stageEvent = double(T.(stageVar));
rkEvent    = double(T.(rkVar));
normEvent  = double(T.(normVar));

keep = isfinite(stageEvent) & isfinite(rkEvent) & isfinite(normEvent) & ...
       stageEvent>=3 & stageEvent<=19 & ...
       rkEvent>=rkMin & rkEvent<=rkMax & ...
       normEvent>0;

stageEvent = round(stageEvent(keep));
normEvent  = normEvent(keep);

%% ================= SUMMARIES =================
nNat = numel(naturalStages);

freqNat     = nan(nNat,1);
meanNormNat = nan(nNat,1);
sdNormNat   = nan(nNat,1);
nNormNat    = nan(nNat,1);

for i = 1:nNat
    s = naturalStages(i);
    idx = stageEvent == s;

    nCut = sum(idx);

    % Natural stages treated as 100-year intervals
    freqNat(i) = nCut / riverLen_km / 100 * 100 * 100;

    x = normEvent(idx);
    x = x(isfinite(x) & x>0);

    nNormNat(i) = numel(x);

    if ~isempty(x)
        meanNormNat(i) = mean(x);

        if numel(x) > 1
            sdNormNat(i) = std(x,0);
        else
            sdNormNat(i) = 0;
        end
    end
end

% Engineered stage 19
idxEng = stageEvent == engStage;
nCutEng = sum(idxEng);

freqEng = nCutEng / riverLen_km / engDuration_yr * 100 * 100;

xEng = normEvent(idxEng);
xEng = xEng(isfinite(xEng) & xEng>0);

nNormEng = numel(xEng);

if ~isempty(xEng)
    meanNormEng = mean(xEng);

    if numel(xEng) > 1
        sdNormEng = std(xEng,0);
    else
        sdNormEng = 0;
    end
else
    meanNormEng = NaN;
    sdNormEng   = NaN;
end

% Dynamic, fixed y-limits for normalized cutoff distance.
% Include the full ±1 SD envelope plus the engineered point.
normVals = [ ...
    meanNormNat - sdNormNat; ...
    meanNormNat + sdNormNat; ...
    meanNormEng; ...
    meanNormEng - sdNormEng; ...
    meanNormEng + sdNormEng];

normVals = normVals(isfinite(normVals));

if isempty(normVals)
    normYLim = [0 6];
else
    yMin = min(normVals);
    yMax = max(normVals);
    rr = yMax - yMin;
    if rr <= 0
        rr = max(abs(yMax),1);
    end

    pad = 0.08*rr;
    normYLim = [max(0,yMin-pad), yMax+pad];

    % neat half-unit ticks where practical
    tickStart = floor(normYLim(1)*2)/2;
    tickEnd   = ceil(normYLim(2)*2)/2;
    normYTick = tickStart:0.5:tickEnd;
end

%% ================= FIGURE =================
fig = figure('Color','w','Units','centimeters', ...
    'Position',[2 2 figWidth_cm figHeight_cm]);

tl = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');

% Reserve explicit space above the panels for Fisk-stage labels.
% This prevents the top labels from being clipped by the figure boundary.
tl.OuterPosition = [0.045 0.20 0.91 0.68];

% -------------------------------------------------
% (a) Cutoff frequency
% -------------------------------------------------
ax1 = nexttile(tl,1);
hold(ax1,'on');

hFreq = plot(ax1, naturalAge, freqNat, '-o', ...
    'Color', colLine, ...
    'LineWidth', 1.6, ...
    'MarkerSize', 6.5, ...
    'MarkerFaceColor', 'w', ...
    'MarkerEdgeColor', colLine);

hFreqEng = plot(ax1, engAge, freqEng, 's', ...
    'Color', colLine, ...
    'MarkerSize', 6.8, ...
    'LineWidth', 1.2, ...
    'MarkerFaceColor', 'w');

text(ax1, 0.02, 0.95, '(a)', ...
    'Units','normalized', ...
    'FontWeight','bold', ...
    'FontSize',10, ...
    'VerticalAlignment','top');

ylabel(ax1,'Cutoffs / 100 km / 100 yr');

styleAxis(ax1, xLim, allAges);
ylim(ax1, freqYLim);
yticks(ax1, freqYTick);

% Main axes itself carries the real upper Fisk-stage axis.
set(ax1, ...
    'XAxisLocation','top', ...
    'XTick',allAges, ...
    'XTickLabel',string(allStages), ...
    'TickDir','in', ...
    'Layer','top', ...
    'Box','on');
xlabel(ax1,'Fisk stage');

% Calendar ages are drawn beneath the same axes; no overlay axes.
addBottomAgeLabels(ax1,allAges);



legend(ax1, [hFreq hFreqEng], ...
    {'Whole RK 600-1400','Stage 19 (engineered)'}, ...
    'Location','northeast', ...
    'Box','off', ...
    'FontSize',8);

% -------------------------------------------------
% (b) Normalized cutoff distance ±1 SD
% -------------------------------------------------
ax2 = nexttile(tl,2);
hold(ax2,'on');

lo = meanNormNat - sdNormNat;
hi = meanNormNat + sdNormNat;
good = isfinite(naturalAge) & isfinite(lo) & isfinite(hi);

hShade = patch(ax2, ...
    [naturalAge(good); flipud(naturalAge(good))], ...
    [lo(good); flipud(hi(good))], ...
    colShade, ...
    'FaceAlpha', 0.55, ...
    'EdgeColor', 'none');

hNorm = plot(ax2, naturalAge, meanNormNat, '-o', ...
    'Color', colLine, ...
    'LineWidth', 1.6, ...
    'MarkerSize', 6.5, ...
    'MarkerFaceColor', 'w', ...
    'MarkerEdgeColor', colLine);

hNormEng = plot(ax2, engAge, meanNormEng, 's', ...
    'Color', colLine, ...
    'MarkerSize', 6.8, ...
    'LineWidth', 1.2, ...
    'MarkerFaceColor', 'w');

text(ax2, 0.02, 0.95, '(b)', ...
    'Units','normalized', ...
    'FontWeight','bold', ...
    'FontSize',10, ...
    'VerticalAlignment','top');

ylabel(ax2,'Mean normalized cutoff distance (-)');

styleAxis(ax2, xLim, allAges);
ylim(ax2, normYLim);
if ~isempty(normYTick)
    yticks(ax2, normYTick);
end

% Main axes itself carries the real upper Fisk-stage axis.
set(ax2, ...
    'XAxisLocation','top', ...
    'XTick',allAges, ...
    'XTickLabel',string(allStages), ...
    'TickDir','in', ...
    'Layer','top', ...
    'Box','on');
xlabel(ax2,'Fisk stage');

% Calendar ages beneath the same axes; no overlay axes.
addBottomAgeLabels(ax2,allAges);



legend(ax2, [hNorm hShade hNormEng], ...
    {'Whole RK 600-1400','\pm1 SD','Stage 19 (engineered)'}, ...
    'Location','northeast', ...
    'Box','off', ...
    'FontSize',8);

%% ================= OUTPUT TABLES =================
naturalSummary = table( ...
    naturalStages, naturalAge, freqNat, meanNormNat, sdNormNat, nNormNat, ...
    'VariableNames', { ...
    'Stage', ...
    'Age_AD', ...
    'CutoffFrequency_per100km_per100yr', ...
    'MeanNormalizedCutoffDistance', ...
    'SD_NormalizedCutoffDistance', ...
    'n'});

engineeredSummary = table( ...
    engStage, engStart, engEnd, engAge, ...
    freqEng, meanNormEng, sdNormEng, nNormEng, ...
    'VariableNames', { ...
    'Stage', ...
    'IntervalStart_AD', ...
    'IntervalEnd_AD', ...
    'PlotAge_AD', ...
    'CutoffFrequency_per100km_per100yr', ...
    'MeanNormalizedCutoffDistance', ...
    'SD_NormalizedCutoffDistance', ...
    'n'});




%% ================= LOCAL FUNCTIONS =================

end

function T = findCutoffTable(S)

    tabs = {};
    names = {};

    [tabs,names] = collectTables(S,"root",tabs,names);

    if isempty(tabs)
        error('No table found in cutoff_clean.mat.');
    end

    score = zeros(numel(tabs),1);

    for i = 1:numel(tabs)

        vn = lower(string(tabs{i}.Properties.VariableNames));

        score(i) = ...
            3*any(contains(vn,"stage")) + ...
            2*any(contains(vn,"rk") | contains(vn,"river")) + ...
            2*any(contains(vn,"norm")) + ...
            log10(max(height(tabs{i}),1));

    end

    [~,ii] = max(score);
    T = tabs{ii};
    fprintf('Selected table: %s\n', names{ii});
end

function [tabs,names] = collectTables(X,prefix,tabs,names)

    if istable(X)
        tabs{end+1} = X;
        names{end+1} = char(prefix);
    elseif isstruct(X) && isscalar(X)
        f = fieldnames(X);
        for i = 1:numel(f)
            [tabs,names] = collectTables( ...
                X.(f{i}), ...
                prefix+"."+f{i}, ...
                tabs,names);
        end
    end
end

function v = findVar(T,candidates)

    vars = string(T.Properties.VariableNames);
    low  = lower(vars);

    for c = candidates
        ii = find(low == lower(c), 1);
        if ~isempty(ii)
            v = char(vars(ii));
            return
        end
    end

    for c = candidates
        ii = find(contains(low, lower(c)), 1);
        if ~isempty(ii)
            v = char(vars(ii));
            return
        end
    end

    error('Could not identify variable among candidates: %s', ...
        strjoin(candidates,", "));
end

function styleAxis(ax,xLim,xTicks)

    ax.FontName = 'Arial';
    ax.FontSize = 8.5;
    ax.LineWidth = 0.75;
    ax.TickDir = 'out';
    ax.Box = 'off';
    ax.Layer = 'top';
    ax.XLim = xLim;
    ax.XTick = xTicks;

    grid(ax,'off');
end

function addBottomAgeLabels(ax,ages)
% Bottom calendar-age labels tied to the SAME axes that carry the real
% upper Fisk-stage axis. This is resize-stable because there is only one axes.

    yl = ylim(ax);
    yr = yl(2)-yl(1);

    for i = 1:numel(ages)
        text(ax,ages(i),yl(1)-0.055*yr,sprintf('%d',ages(i)), ...
            'HorizontalAlignment','right', ...
            'VerticalAlignment','top', ...
            'Rotation',45, ...
            'FontName','Arial', ...
            'FontSize',8.2, ...
            'Clipping','off');
    end

    xl = xlim(ax);
    text(ax,mean(xl),yl(1)-0.19*yr,'Year AD', ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','top', ...
        'FontName','Arial', ...
        'FontSize',9.2, ...
        'Clipping','off');
end
