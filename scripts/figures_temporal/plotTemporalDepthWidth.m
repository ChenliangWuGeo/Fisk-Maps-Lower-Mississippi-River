function plotTemporalDepthWidth()
% Plotting function; displays figures without writing files.


%% ========================================================================
% 1. SETTINGS
%% ========================================================================

stages = (3:19)';

% Fisk-stage chronology (AD)
stageAgeAD = [350;450;550;650;750;850;950;1050;1150;1250;1350;1450;1550;1650;1765;1820;1880];


% JGR: Earth Surface full-width target size
figWidth_cm  = 18.0;
figHeight_cm = 13.5;

regionEdges = [600 1000 1500];
regionNames = ["Downstream RK 600-1000","Upstream RK 1000-1500"];

% QC
fillLower  = 0;
fillUpper  = 80;

barLower   = 5;
barUpper   = 80;

otherLower = 5;
otherUpper = 80;

alpha = 0.05;

% slight x-offset for regional depth curves
xOffsetDepth = [-0.10 0.10];

% marker area: enlarged contrast relative to v6
markerAreaMin = 8;
markerAreaMax = 75;

% colors
downColor  = [0.20 0.45 0.75];
upColor    = [0.85 0.35 0.15];
wholeColor = [0.15 0.15 0.15];


% shading alpha
depthShadeAlpha = 0.12;
widthShadeAlpha = 0.12;

%% ========================================================================
% 2. LOCATE PROJECT ROOT
%% ========================================================================

thisFile = mfilename('fullpath');

if isempty(thisFile)
    here = pwd;
else
    here = fileparts(thisFile);
end

projectRoot = here;

while ~isfolder(fullfile(projectRoot,'data_processed')) || ...
      ~isfolder(fullfile(projectRoot,'data_repository'))

    parentDir = fileparts(projectRoot);

    if strcmp(parentDir,projectRoot)
        error('Could not locate project root from: %s',here);
    end

    projectRoot = parentDir;
end

procDir = fullfile(projectRoot,'data_processed');
repoDir = fullfile(projectRoot,'data_repository','processed_data');


%% ========================================================================
% 3. FILE PATHS
%% ========================================================================

wdFile = fullfile(procDir,'width_depth_clean.mat');

barPolyFile = fullfile(repoDir,'bar_thickness_polygon_means.csv');

if ~isfile(barPolyFile)
    barPolyFile = fullfile(repoDir,'bar_thickness_polygon_means_natural.csv');
end

otherPolyFile = fullfile(repoDir,'other_depth_polygon_means.csv');

assert(isfile(wdFile),'Missing file: %s',wdFile);
assert(isfile(barPolyFile),'Missing bar polygon file.');
assert(isfile(otherPolyFile),'Missing other polygon file.');

%% ========================================================================
% 4. LOAD CANONICAL WD
%% ========================================================================

S = load(wdFile,'WD');
assert(isfield(S,'WD'),'width_depth_clean.mat missing WD.');
WD = S.WD;

%% ------------------------------------------------------------------------
% Fill bend means
%% ------------------------------------------------------------------------

Df = WD.depth;

fillStage = toNumeric(Df.stage);
fillRK    = toNumeric(Df.RK_km);
fillVal   = toNumeric(Df.channel_fill_m);

keep = ...
    isfinite(fillStage) & ...
    isfinite(fillRK) & ...
    isfinite(fillVal) & ...
    fillStage >= min(stages) & ...
    fillStage <= max(stages) & ...
    fillRK >= 600 & ...
    fillRK <= 1500 & ...
    fillVal >= fillLower & ...
    fillVal <= fillUpper;

Tfill = table( ...
    fillStage(keep), ...
    fillRK(keep), ...
    fillVal(keep), ...
    repmat("fill",nnz(keep),1), ...
    'VariableNames',{'stage','RK_km','value_m','archive'});

%% ------------------------------------------------------------------------
% Width bend-level means
%% ------------------------------------------------------------------------

Dw = WD.width;

widthStage = toNumeric(Dw.stage);
widthRK    = toNumeric(Dw.RK_km);
widthVal   = toNumeric(Dw.width_m);

keep = ...
    isfinite(widthStage) & ...
    isfinite(widthRK) & ...
    isfinite(widthVal) & ...
    widthStage >= min(stages) & ...
    widthStage <= max(stages) & ...
    widthRK >= 600 & ...
    widthRK <= 1500;

Twidth = table( ...
    widthStage(keep), ...
    widthRK(keep), ...
    widthVal(keep), ...
    'VariableNames',{'stage','RK_km','value_m'});

%% ========================================================================
% 5. LOAD BAR POLYGON MEANS
%% ========================================================================

Tb = readtable(barPolyFile,'VariableNamingRule','preserve');

barStageVar = findVar(Tb,["stage","Stage"]);
barRKVar    = findVar(Tb,["RK_km","rk_km","RK","river_km"]);
barValVar   = findVar(Tb,[ ...
    "mean_thickness_m","polygon_mean_thickness_m","thickness_m", ...
    "bar_thickness_m","channel_belt_thickness_m","value_m","thickness"]);

barStage = toNumeric(Tb.(barStageVar));
barRK    = toNumeric(Tb.(barRKVar));
barVal   = toNumeric(Tb.(barValVar));

keep = ...
    isfinite(barStage) & ...
    isfinite(barRK) & ...
    isfinite(barVal) & ...
    barStage >= min(stages) & ...
    barStage <= max(stages) & ...
    barRK >= 600 & ...
    barRK <= 1500 & ...
    barVal >= barLower & ...
    barVal <= barUpper;

Tbar = table( ...
    barStage(keep), ...
    barRK(keep), ...
    barVal(keep), ...
    repmat("bar",nnz(keep),1), ...
    'VariableNames',{'stage','RK_km','value_m','archive'});

%% ========================================================================
% 6. LOAD OTHER POLYGON MEANS
%% ========================================================================

To = readtable(otherPolyFile,'VariableNamingRule','preserve');

otherStageVar = findVar(To,["stage","Stage"]);
otherRKVar    = findVar(To,["RK_km","rk_km","RK","river_km"]);
otherValVar   = findVar(To,[ ...
    "mean_thickness_m","polygon_mean_thickness_m","thickness_m", ...
    "channel_belt_thickness_m","other_thickness_m","value_m","depth_m","thickness"]);

otherStage = toNumeric(To.(otherStageVar));
otherRK    = toNumeric(To.(otherRKVar));
otherVal   = toNumeric(To.(otherValVar));

keep = ...
    isfinite(otherStage) & ...
    isfinite(otherRK) & ...
    isfinite(otherVal) & ...
    otherStage >= min(stages) & ...
    otherStage <= max(stages) & ...
    otherRK >= 600 & ...
    otherRK <= 1500 & ...
    otherVal >= otherLower & ...
    otherVal <= otherUpper;

Tother = table( ...
    otherStage(keep), ...
    otherRK(keep), ...
    otherVal(keep), ...
    repmat("other",nnz(keep),1), ...
    'VariableNames',{'stage','RK_km','value_m','archive'});

%% ========================================================================
% 7. COMBINE DEPTH
%% ========================================================================

Tdepth = [Tfill;Tbar;Tother];

%% ========================================================================
% DEPTH SAMPLE-SIZE AUDIT
% Each n in the figure is the number of independent geomorphic units
% WITHIN ONE stage AND ONE region, not the total number of polygons.
%% ========================================================================

fprintf('\n============================================\n');
fprintf('DEPTH INDEPENDENT-UNIT COUNT AUDIT\n');
fprintf('============================================\n');
fprintf('Total depth units in RK 600-1500 after QC: %d\n',height(Tdepth));
fprintf('  fill bends     = %d\n',sum(Tdepth.archive=="fill"));
fprintf('  bar polygons   = %d\n',sum(Tdepth.archive=="bar"));
fprintf('  other polygons = %d\n',sum(Tdepth.archive=="other"));

countRows = [];
for ir = 1:2
    if ir==1
        inReg = Tdepth.RK_km >= regionEdges(ir) & Tdepth.RK_km < regionEdges(ir+1);
    else
        inReg = Tdepth.RK_km >= regionEdges(ir) & Tdepth.RK_km <= regionEdges(ir+1);
    end
    for is = 1:numel(stages)
        ss = stages(is);
        kk = inReg & Tdepth.stage==ss;
        countRows = [countRows; ...
            ss, ir, ...
            sum(kk & Tdepth.archive=="fill"), ...
            sum(kk & Tdepth.archive=="bar"), ...
            sum(kk & Tdepth.archive=="other"), ...
            sum(kk)]; %#ok<AGROW>
    end
end

DepthCountAudit = array2table(countRows, ...
    'VariableNames',{'stage','region_code','n_fill','n_bar','n_other','n_total'});
DepthCountAudit.region = strings(height(DepthCountAudit),1);
DepthCountAudit.region(DepthCountAudit.region_code==1) = regionNames(1);
DepthCountAudit.region(DepthCountAudit.region_code==2) = regionNames(2);
DepthCountAudit = movevars(DepthCountAudit,'region','After','stage');

disp(DepthCountAudit(:,{'stage','region','n_fill','n_bar','n_other','n_total'}));


%% ========================================================================
% 8. SUMMARIES
%% ========================================================================

DepthRegional = summarizeRegions(Tdepth,stages,regionEdges,regionNames,alpha);
WidthRegional = summarizeRegions(Twidth,stages,regionEdges,regionNames,alpha);
WidthWhole    = summarizeWhole(Twidth,stages,alpha);

% Map stage number to chronology
DepthRegional.age_AD = stageToAge(DepthRegional.stage,stages,stageAgeAD);
WidthRegional.age_AD = stageToAge(WidthRegional.stage,stages,stageAgeAD);
WidthWhole.age_AD    = stageToAge(WidthWhole.stage,stages,stageAgeAD);

%% ========================================================================
% 9. FIGURE
%% ========================================================================

fig = figure('Color','w');
set(fig,'Units','centimeters');
set(fig,'Position',[2 2 figWidth_cm figHeight_cm]);
set(fig,'PaperUnits','centimeters');
set(fig,'PaperPosition',[0 0 figWidth_cm figHeight_cm]);
set(fig,'PaperSize',[figWidth_cm figHeight_cm]);

tl = tiledlayout(fig,2,1,'TileSpacing','compact','Padding','compact');

%% ------------------------------------------------------------------------
% DEPTH
%% ------------------------------------------------------------------------

ax1 = nexttile(tl,1);
hold(ax1,'on');

regionColors = [downColor;upColor];
hDepth = gobjects(2,1);
hSDdepth = gobjects(1);

nDepthAll = DepthRegional.n(isfinite(DepthRegional.n) & DepthRegional.n>0);
nMaxDepth = max(nDepthAll,[],'omitnan');
nSmallDepth = min(nDepthAll);
nLargeDepth = max(nDepthAll);

for ir = 1:2

    idx = DepthRegional.region == regionNames(ir);

    x  = DepthRegional.age_AD(idx);
    y  = DepthRegional.mean_value(idx);
    sd = DepthRegional.sd(idx);
    nn = DepthRegional.n(idx);

    addShadedEnvelope(ax1,x,y-sd,y+sd,regionColors(ir,:),depthShadeAlpha);

    hDepth(ir) = plot(ax1,x,y,'-','Color',regionColors(ir,:),'LineWidth',1.6);

    markerArea = scaleMarkerArea(nn,nMaxDepth,markerAreaMin,markerAreaMax);

    scatter(ax1,x,y,markerArea,'o', ...
        'MarkerFaceColor',regionColors(ir,:), ...
        'MarkerEdgeColor',regionColors(ir,:), ...
        'MarkerFaceAlpha',0.45, ...
        'MarkerEdgeAlpha',0.70, ...
        'LineWidth',0.8, ...
        'HandleVisibility','off');

end

% Sample-size legend handles.
% IMPORTANT: use plot() rather than scatter() here because some MATLAB
% versions normalize scatter marker icons inside legends.
sizeAreasDepth = scaleMarkerArea([nSmallDepth; nLargeDepth], ...
    nMaxDepth,markerAreaMin,markerAreaMax);

% scatter size is area in points^2; plot MarkerSize is diameter in points
legendMSDepth = sqrt(sizeAreasDepth);

hDsmall = plot(ax1,nan,nan,'o', ...
    'LineStyle','none', ...
    'MarkerSize',legendMSDepth(1), ...
    'MarkerFaceColor',[0.75 0.75 0.75], ...
    'MarkerEdgeColor',[0.45 0.45 0.45], ...
    'LineWidth',0.8);

hDlarge = plot(ax1,nan,nan,'o', ...
    'LineStyle','none', ...
    'MarkerSize',legendMSDepth(2), ...
    'MarkerFaceColor',[0.75 0.75 0.75], ...
    'MarkerEdgeColor',[0.45 0.45 0.45], ...
    'LineWidth',0.8);

ylabel(ax1,'Mean channelbelt thickness (m)');
ageTicks = stageAgeAD;
set(ax1, ...
    'XAxisLocation','top', ...
    'XTick',ageTicks, ...
    'XTickLabel',string(stages));
xlabel(ax1,'Fisk stage');
xlim(ax1,[stageAgeAD(1)-40 stageAgeAD(end)+55]);




% Dummy patch handles used only for a robust legend
hSDlegend1 = patch(ax1,nan,nan,downColor, ...
    'FaceAlpha',depthShadeAlpha, ...
    'EdgeColor','none');


legend(ax1, ...
    [hDepth(1); hDepth(2); hSDlegend1; hDsmall; hDlarge], ...
    {char(regionNames(1)), char(regionNames(2)), ...
     '\pm1 SD', ...
     sprintf('n = %d',nSmallDepth), ...
     sprintf('n = %d',nLargeDepth)}, ...
    'Location','best', ...
    'Box','off','NumColumns',2);

set(ax1,'TickDir','in','Layer','top','FontSize',8);
box(ax1,'on');

text(ax1,0.015,0.965,'(a)', ...
    'Units','normalized', ...
    'FontWeight','bold', ...
    'FontSize',9, ...
    'HorizontalAlignment','left', ...
    'VerticalAlignment','top');

%% ------------------------------------------------------------------------
% WIDTH
%% ------------------------------------------------------------------------

ax2 = nexttile(tl,2);
hold(ax2,'on');

xw  = WidthWhole.age_AD;
yw  = WidthWhole.mean_value;
sdw = WidthWhole.sd;
nnw = WidthWhole.n;

% whole-reach shading
addShadedEnvelope(ax2,xw,yw-sdw,yw+sdw,wholeColor,widthShadeAlpha);

% faint regional curves
hReg = gobjects(2,1);
for ir = 1:2

    idx = WidthRegional.region == regionNames(ir);
    xr  = WidthRegional.age_AD(idx);
    yr  = WidthRegional.mean_value(idx);

    faintColor = 0.55*regionColors(ir,:) + 0.45*[1 1 1];

    hReg(ir) = plot(ax2,xr,yr,'-','Color',faintColor,'LineWidth',0.9);

end

% whole-reach primary curve
hWhole = plot(ax2,xw,yw,'-','Color',wholeColor,'LineWidth',1.9);

nWidthAll = nnw(isfinite(nnw) & nnw>0);
nMaxWidth = max(nWidthAll,[],'omitnan');
nSmallWidth = min(nWidthAll);
nLargeWidth = max(nWidthAll);

markerAreaWhole = scaleMarkerArea(nnw,nMaxWidth,markerAreaMin,markerAreaMax);

scatter(ax2,xw,yw,markerAreaWhole,'o', ...
    'MarkerFaceColor',wholeColor, ...
    'MarkerEdgeColor',wholeColor, ...
    'MarkerFaceAlpha',0.45, ...
    'MarkerEdgeAlpha',0.75, ...
    'LineWidth',0.8, ...
    'HandleVisibility','off');

% Sample-size legend handles.
% Use plot() markers so the legend preserves visibly different sizes.
sizeAreasWidth = scaleMarkerArea([nSmallWidth; nLargeWidth], ...
    nMaxWidth,markerAreaMin,markerAreaMax);

legendMSWidth = sqrt(sizeAreasWidth);

hWsmall = plot(ax2,nan,nan,'o', ...
    'LineStyle','none', ...
    'MarkerSize',legendMSWidth(1), ...
    'MarkerFaceColor',[0.75 0.75 0.75], ...
    'MarkerEdgeColor',[0.45 0.45 0.45], ...
    'LineWidth',0.8);

hWlarge = plot(ax2,nan,nan,'o', ...
    'LineStyle','none', ...
    'MarkerSize',legendMSWidth(2), ...
    'MarkerFaceColor',[0.75 0.75 0.75], ...
    'MarkerEdgeColor',[0.45 0.45 0.45], ...
    'LineWidth',0.8);

ylabel(ax2,'Mean channel width (m)');
xlabel(ax2,'Year AD');
set(ax2, ...
    'XAxisLocation','bottom', ...
    'XTick',ageTicks, ...
    'XTickLabel',string(ageTicks));
xtickangle(ax2,45);
xlim(ax2,[stageAgeAD(1)-40 stageAgeAD(end)+55]);




% Dummy patch handles used only for a robust legend
hSDlegend2 = patch(ax2,nan,nan,wholeColor, ...
    'FaceAlpha',widthShadeAlpha, ...
    'EdgeColor','none');


legend(ax2, ...
    [hWhole; hReg(1); hReg(2); hSDlegend2; hWsmall; hWlarge], ...
    {'Whole RK 600-1500', ...
     'Downstream RK 600-1000', ...
     'Upstream RK 1000-1500', ...
     '\pm1 SD', ...
     sprintf('n = %d',nSmallWidth), ...
     sprintf('n = %d',nLargeWidth)}, ...
    'Location','best', ...
    'Box','off','NumColumns',2);

set(ax2,'TickDir','in','Layer','top','FontSize',8);
box(ax2,'on');

text(ax2,0.015,0.965,'(b)', ...
    'Units','normalized', ...
    'FontWeight','bold', ...
    'FontSize',9, ...
    'HorizontalAlignment','left', ...
    'VerticalAlignment','top');

drawnow;

% No panel or overall titles.
% No overlaid axes are used: the upper panel itself carries Fisk-stage
% ticks at the top, and the lower panel carries calendar ages at the bottom.
% This keeps axes aligned when the figure is resized.

%% ========================================================================
% 10. EXPORT
%% ========================================================================



%% ========================================================================
% LOCAL FUNCTIONS
%% ========================================================================


end

function x = toNumeric(v)
    if isnumeric(v)
        x = double(v);
    else
        x = str2double(string(v));
    end
    x = x(:);
end

function vname = findVar(T,candidates)

    names = string(T.Properties.VariableNames);
    normNames = normalizeNames(names);
    cand      = normalizeNames(string(candidates));

    for i = 1:numel(cand)
        idx = find(normNames == cand(i),1,'first');
        if ~isempty(idx)
            vname = names(idx);
            return
        end
    end

    for i = 1:numel(cand)
        idx = find(contains(normNames,cand(i)),1,'first');
        if ~isempty(idx)
            vname = names(idx);
            return
        end
    end

    error('Could not identify variable.');
end

function s = normalizeNames(s)
    s = lower(string(s));
    s = regexprep(s,'[^a-z0-9]','');
end

function S = summarizeWhole(T,stages,alpha)

    stageOut = stages;
    meanOut = nan(numel(stages),1);
    sdOut   = nan(numel(stages),1);
    seOut   = nan(numel(stages),1);
    ciLoOut = nan(numel(stages),1);
    ciHiOut = nan(numel(stages),1);
    nOut    = zeros(numel(stages),1);

    for is = 1:numel(stages)

        vals = T.value_m(T.stage==stages(is));
        vals = vals(isfinite(vals));

        n = numel(vals);
        nOut(is) = n;

        if n >= 1
            mu = mean(vals,'omitnan');
            meanOut(is) = mu;

            if n >= 2
                s = std(vals,0,'omitnan');
                se = s/sqrt(n);
                tcrit = tinv(1-alpha/2,n-1);

                sdOut(is) = s;
                seOut(is) = se;
                ciLoOut(is) = mu - tcrit*se;
                ciHiOut(is) = mu + tcrit*se;
            end
        end

    end

    S = table(stageOut,meanOut,sdOut,seOut,ciLoOut,ciHiOut,nOut, ...
        'VariableNames',{'stage','mean_value','sd','se','ci_low','ci_high','n'});
end

function S = summarizeRegions(T,stages,regionEdges,regionNames,alpha)

    stageOut = [];
    regionOut = strings(0,1);
    meanOut = [];
    sdOut = [];
    seOut = [];
    ciLoOut = [];
    ciHiOut = [];
    nOut = [];

    for ir = 1:numel(regionNames)

        if ir < numel(regionNames)
            inRegion = T.RK_km >= regionEdges(ir) & T.RK_km < regionEdges(ir+1);
        else
            inRegion = T.RK_km >= regionEdges(ir) & T.RK_km <= regionEdges(ir+1);
        end

        for is = 1:numel(stages)

            vals = T.value_m(inRegion & T.stage==stages(is));
            vals = vals(isfinite(vals));
            n = numel(vals);

            stageOut(end+1,1) = stages(is); %#ok<AGROW>
            regionOut(end+1,1) = regionNames(ir); %#ok<AGROW>
            nOut(end+1,1) = n; %#ok<AGROW>

            if n >= 1
                mu = mean(vals,'omitnan');
                meanOut(end+1,1) = mu; %#ok<AGROW>

                if n >= 2
                    s = std(vals,0,'omitnan');
                    se = s/sqrt(n);
                    tcrit = tinv(1-alpha/2,n-1);

                    sdOut(end+1,1) = s; %#ok<AGROW>
                    seOut(end+1,1) = se; %#ok<AGROW>
                    ciLoOut(end+1,1) = mu - tcrit*se; %#ok<AGROW>
                    ciHiOut(end+1,1) = mu + tcrit*se; %#ok<AGROW>
                else
                    sdOut(end+1,1) = NaN; %#ok<AGROW>
                    seOut(end+1,1) = NaN; %#ok<AGROW>
                    ciLoOut(end+1,1) = NaN; %#ok<AGROW>
                    ciHiOut(end+1,1) = NaN; %#ok<AGROW>
                end
            else
                meanOut(end+1,1) = NaN; %#ok<AGROW>
                sdOut(end+1,1) = NaN; %#ok<AGROW>
                seOut(end+1,1) = NaN; %#ok<AGROW>
                ciLoOut(end+1,1) = NaN; %#ok<AGROW>
                ciHiOut(end+1,1) = NaN; %#ok<AGROW>
            end
        end
    end

    S = table(stageOut,regionOut,meanOut,sdOut,seOut,ciLoOut,ciHiOut,nOut, ...
        'VariableNames',{'stage','region','mean_value','sd','se','ci_low','ci_high','n'});
end

function A = scaleMarkerArea(n,nMax,aMin,aMax)

    A = nan(size(n));
    good = isfinite(n) & n > 0;

    if ~any(good)
        return
    end

    if ~isfinite(nMax) || nMax <= 1
        A(good) = aMax;
        return
    end

    A(good) = aMin + (aMax-aMin) * (n(good)-1) / (nMax-1);
end

function h = addShadedEnvelope(ax,x,lo,hi,color,alphaValue)

    good = isfinite(x) & isfinite(lo) & isfinite(hi);
    idx = find(good);

    if isempty(idx)
        return
    end

    gaps = diff(idx);
    segStart = [1 find(gaps>1)+1];
    segEnd   = [find(gaps>1) numel(idx)];

    for k = 1:numel(segStart)

        ii = idx(segStart(k):segEnd(k));

        if numel(ii) < 2
            continue
        end

        xx = x(ii);
        ll = lo(ii);
        hh = hi(ii);

        patch(ax, ...
            [xx(:)' fliplr(xx(:)')], ...
            [ll(:)' fliplr(hh(:)')], ...
            color, ...
            'EdgeColor','none', ...
            'FaceAlpha',alphaValue, ...
            'HandleVisibility','off');
    end
end


function age = stageToAge(stage,stageList,ageList)
age = nan(size(stage));
for i = 1:numel(stageList)
    age(stage==stageList(i)) = ageList(i);
end
end

