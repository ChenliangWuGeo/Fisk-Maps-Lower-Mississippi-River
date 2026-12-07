function plotTemporalSinuositySlope()
% Plotting function; displays figures without writing files.


%% 0) Locate project root and inputs
root = fileparts(mfilename('fullpath')); if isempty(root), root = pwd; end
while ~isfolder(fullfile(root,'data_processed'))
    parent = fileparts(root);
    if strcmp(parent,root)
        error('Place this script within the Fisk project tree containing data_processed.');
    end
    root = parent;
end
inS = fullfile(root,'data_processed','sinuosity_clean.mat');
inB = fullfile(root,'data_processed','bed_slope_clean.mat');
assert(isfile(inS),'Missing %s',inS);
assert(isfile(inB),'Missing %s',inB);


%% 1) Settings
stages   = (3:19)';
stageAge = [350;450;550;650;750;850;950;1050;1150;1250;1350;1450;1550;1650;1765;1820;1880];
nS = numel(stages);

edges = 700:100:1500;
nB = numel(edges)-1;
downIdx = find(edges(1:end-1) >= 700  & edges(2:end) <= 1100);
upIdx   = find(edges(1:end-1) >= 1100 & edges(2:end) <= 1500);
wholeIdx = 1:nB;

fontName  = 'Arial';
fontAxis  = 8.1;
fontLabel = 8.9;
fontPanel = 9.4;
fontStage = 7.2;

figWidth_in  = 6.8;
figHeight_in = 6.0;

colWhole = [0.10 0.10 0.10];
colDown  = [0.18 0.45 0.75];
colUp    = [0.82 0.42 0.12];
colZero  = [0.65 0.65 0.65];
colShadeWhole = [0.75 0.75 0.75];

% bin colors for diagnostic per-interval figure
binColors = lines(nB);

lwWhole = 1.7;
lwReg   = 1.45;
msWhole = 4.8;
msReg   = 4.6;
lineDown = '-';
lineUp   = ':';

xMin = 300; xMax = 1900;
xt = [350 450 550 650 750 850 950 1050 1150 1250 1350 1450 1550 1650 1765 1820 1880];

%% 2) Load cleaned data
A = load(inS); B = load(inB);
assert(isfield(A,'S') && isfield(A.S,'sinuosity'), 'Expected S.sinuosity in sinuosity_clean.mat');
assert(isfield(B,'P') && isfield(B.P,'spatial') && isfield(B.P.spatial,'profiles'), ...
    'Expected P.spatial.profiles in bed_slope_clean.mat');
sinu = A.S.sinuosity;
slopes = B.P.spatial.profiles;

%% 3) Stage-specific 100-km bin means
SM = nan(nS,nB); BM = nan(nS,nB); SN = zeros(nS,nB); BN = zeros(nS,nB);
for i = 1:nS
    st = stages(i);
    idx = find(arrayfun(@(q) double(q.stage)==st, sinu),1);
    if ~isempty(idx)
        [SM(i,:), SN(i,:)] = localBinMean(sinu(idx).RK, sinu(idx).sinuosity, edges);
    end
    idx = find(arrayfun(@(q) double(q.stage)==st, slopes),1);
    if ~isempty(idx)
        if isfield(slopes,'slope_dimensionless')
            vv = slopes(idx).slope_dimensionless;
        elseif isfield(slopes,'Slope_dimensionless')
            vv = slopes(idx).Slope_dimensionless;
        elseif isfield(slopes,'slope_m_per_km')
            vv = slopes(idx).slope_m_per_km / 1000;
        else
            error('Unrecognized slope profile field.');
        end
        [BM(i,:), BN(i,:)] = localBinMean(slopes(idx).RK, vv, edges);
    end
end

%% 4) Reach-specific anomalies
SAnom = SM - mean(SM,1,'omitnan');
BAnom = BM - mean(BM,1,'omitnan');
BAnomPlot = BAnom * 1e5;

[sinuWhole, sinuWholeSD, sinuWholeN] = localSummarize(SAnom, wholeIdx);
[sinuDown,  sinuDownSD,  sinuDownN]  = localSummarize(SAnom, downIdx);
[sinuUp,    sinuUpSD,    sinuUpN]    = localSummarize(SAnom, upIdx);
[slopeWhole, slopeWholeSD, slopeWholeN] = localSummarize(BAnomPlot, wholeIdx);
[slopeDown,  slopeDownSD,  slopeDownN]  = localSummarize(BAnomPlot, downIdx);
[slopeUp,    slopeUpSD,    slopeUpN]    = localSummarize(BAnomPlot, upIdx);

%% 5) Save summary tables
T = table(stages, stageAge, ...
    sinuWhole, sinuWholeSD, sinuWholeN, sinuDown, sinuDownSD, sinuDownN, sinuUp, sinuUpSD, sinuUpN, ...
    slopeWhole, slopeWholeSD, slopeWholeN, slopeDown, slopeDownSD, slopeDownN, slopeUp, slopeUpSD, slopeUpN, ...
    'VariableNames',{'Stage','Age_AD', ...
    'SinuWhole','SinuWholeSD','SinuWhole_nBins', 'SinuDown','SinuDownSD','SinuDown_nBins', 'SinuUp','SinuUpSD','SinuUp_nBins', ...
    'SlopeWhole_x1e5','SlopeWholeSD_x1e5','SlopeWhole_nBins', 'SlopeDown_x1e5','SlopeDownSD_x1e5','SlopeDown_nBins', 'SlopeUp_x1e5','SlopeUpSD_x1e5','SlopeUp_nBins'});



binLabels = strings(nB,1);
for j = 1:nB
    binLabels(j) = sprintf('RK%d_%d',edges(j),edges(j+1));
end
Q = table(stages(kron((1:nS)',ones(nB,1))), repmat(edges(1:end-1)',nS,1), repmat(edges(2:end)',nS,1), ...
    reshape(SN',[],1), reshape(BN',[],1), reshape(SM',[],1), reshape(SAnom',[],1), ...
    reshape(BM',[],1), reshape(BAnomPlot',[],1), ...
    'VariableNames',{'Stage','RKmin','RKmax','SinuN','SlopeN','SinuBinMean','SinuAnomaly','SlopeBinMean','SlopeAnomaly_x1e5'});


%% 6) Main 2x2 figure
fig = figure('Color','w','Units','inches','Position',[1 1 figWidth_in figHeight_in],'PaperPositionMode','auto');
tl = tiledlayout(fig,2,2,'TileSpacing','compact','Padding','loose');
isNat = stages <= 18;
is19  = stages == 19;

ylSinu = [-0.8 0.8];
ylSlopeWhole = [-2.0 2.0];
% expanded bottom-right range so SD shading is not cropped
regSlopeAll = [slopeDown(isNat)-slopeDownSD(isNat); slopeDown(isNat)+slopeDownSD(isNat); ...
               slopeUp(isNat)-slopeUpSD(isNat);     slopeUp(isNat)+slopeUpSD(isNat); ...
               slopeDown(is19); slopeUp(is19)];
regSlopeAll = regSlopeAll(isfinite(regSlopeAll));
if isempty(regSlopeAll)
    ylSlopeReg = [-2.3 2.3];
else
    tmpMin = min(regSlopeAll); tmpMax = max(regSlopeAll);
    pad = max(0.18*(tmpMax-tmpMin),0.20);
    ylSlopeReg = [floor((tmpMin-pad)*10)/10, ceil((tmpMax+pad)*10)/10];
    % keep a little symmetry / readability
    ylSlopeReg(1) = min(ylSlopeReg(1), -2.3);
    ylSlopeReg(2) = max(ylSlopeReg(2),  2.3);
end

% (a) whole sinuosity
ax1 = nexttile(tl,1); hold(ax1,'on');
localAddSDPatch(ax1, stageAge(isNat), sinuWhole(isNat), sinuWholeSD(isNat), colShadeWhole, 0.38);
pWholeS = plot(ax1, stageAge(isNat), sinuWhole(isNat), '-o', 'Color', colWhole, 'LineWidth', lwWhole, ...
    'MarkerFaceColor', colWhole, 'MarkerEdgeColor','w','MarkerSize',msWhole);
pZero1 = yline(ax1,0,'--','Color',colZero,'LineWidth',1.0);
pStage19S = plot(ax1, stageAge(is19), sinuWhole(is19), 's', 'Color', colWhole, 'LineWidth',1.1, ...
    'MarkerFaceColor','white','MarkerEdgeColor',colWhole, 'MarkerSize',5.8);
xlim(ax1,[xMin xMax]); ylim(ax1,ylSinu);
set(ax1,'XTick',stageAge,'XTickLabel',[],'XAxisLocation','top');
ylabel(ax1,'Sinuosity anomaly','FontName',fontName,'FontSize',fontLabel);
text(ax1,0.03,0.95,'(a)','Units','normalized','FontWeight','bold','FontSize',fontPanel,'VerticalAlignment','top');
localAddStageLabels(ax1, stageAge, stages, ylSinu, fontName, fontStage, fontLabel);
hPatchLegend = patch(ax1, nan, nan, colShadeWhole, 'FaceAlpha',0.38, 'EdgeColor','none');
legend(ax1,[pWholeS hPatchLegend pZero1 pStage19S], ...
    {'Mean reach-detrended anomaly','\times1 SD across 100-km reaches','Zero anomaly','Stage 19 (engineered cutoff)'}, ...
    'Location','southwest','Box','off','FontName',fontName,'FontSize',fontAxis-0.2);
set(ax1,'FontName',fontName,'FontSize',fontAxis,'LineWidth',0.75,'Layer','top','Box','on');

% (b) regional sinuosity
ax2 = nexttile(tl,2); hold(ax2,'on');
localAddSDPatch(ax2, stageAge(isNat), sinuDown(isNat), sinuDownSD(isNat), colDown, 0.18);
localAddSDPatch(ax2, stageAge(isNat), sinuUp(isNat),   sinuUpSD(isNat),   colUp,   0.16);
pDownS = plot(ax2, stageAge(isNat), sinuDown(isNat), [lineDown 'o'], 'Color', colDown, 'LineWidth', lwReg, ...
    'MarkerFaceColor','white', 'MarkerEdgeColor',colDown, 'MarkerSize',msReg);
pUpS = plot(ax2, stageAge(isNat), sinuUp(isNat), [lineUp 'o'], 'Color', colUp, 'LineWidth', lwReg, ...
    'MarkerFaceColor','white', 'MarkerEdgeColor',colUp, 'MarkerSize',msReg);
pZero2 = yline(ax2,0,'--','Color',colZero,'LineWidth',1.0);
plot(ax2, stageAge(is19), sinuDown(is19), 's', 'Color',colDown, 'LineWidth',1.1, 'MarkerFaceColor','white', 'MarkerSize',5.6,'HandleVisibility','off');
plot(ax2, stageAge(is19), sinuUp(is19),   's', 'Color',colUp,   'LineWidth',1.1, 'MarkerFaceColor','white', 'MarkerSize',5.6,'HandleVisibility','off');
pStage19S_reg = plot(ax2, NaN, NaN, 's', ...
    'Color',[0.25 0.25 0.25],'LineWidth',1.1,'MarkerFaceColor','white','MarkerSize',5.8);
xlim(ax2,[xMin xMax]); ylim(ax2,ylSinu);
set(ax2,'XTick',stageAge,'XTickLabel',[],'XAxisLocation','top');
text(ax2,0.03,0.95,'(b)','Units','normalized','FontWeight','bold','FontSize',fontPanel,'VerticalAlignment','top');
localAddStageLabels(ax2, stageAge, stages, ylSinu, fontName, fontStage, fontLabel);
legend(ax2,[pDownS pUpS pZero2 pStage19S_reg], ...
    {'Downstream RK700-1100','Upstream RK1100-1500','Zero anomaly','Stage 19 (engineered cutoff)'}, ...
    'Location','southwest','Box','off','FontName',fontName,'FontSize',fontAxis-0.2);
set(ax2,'FontName',fontName,'FontSize',fontAxis,'LineWidth',0.75,'Layer','top','Box','on');

% (c) whole slope
ax3 = nexttile(tl,3); hold(ax3,'on');
localAddSDPatch(ax3, stageAge(isNat), slopeWhole(isNat), slopeWholeSD(isNat), colShadeWhole, 0.38);
pWholeB = plot(ax3, stageAge(isNat), slopeWhole(isNat), '-o', 'Color', colWhole, 'LineWidth', lwWhole, ...
    'MarkerFaceColor', colWhole, 'MarkerEdgeColor','w','MarkerSize',msWhole);
pZero3 = yline(ax3,0,'--','Color',colZero,'LineWidth',1.0);
pStage19B = plot(ax3, stageAge(is19), slopeWhole(is19), 's', 'Color', colWhole, 'LineWidth',1.1, ...
    'MarkerFaceColor','white', 'MarkerEdgeColor',colWhole, 'MarkerSize',5.8);
xlim(ax3,[xMin xMax]); ylim(ax3,ylSlopeWhole); xticks(ax3,xt); xticklabels(ax3,compose('%d',xt));
xlabel(ax3,'Year AD','FontName',fontName,'FontSize',fontLabel);
ylabel(ax3,'Bed-slope anomaly (\times10^{-5})','FontName',fontName,'FontSize',fontLabel);
text(ax3,0.03,0.95,'(c)','Units','normalized','FontWeight','bold','FontSize',fontPanel,'VerticalAlignment','top');
set(ax3,'FontName',fontName,'FontSize',fontAxis,'LineWidth',0.75,'Layer','top','Box','on');


% (d) regional slope
ax4 = nexttile(tl,4); hold(ax4,'on');
localAddSDPatch(ax4, stageAge(isNat), slopeDown(isNat), slopeDownSD(isNat), colDown, 0.18);
localAddSDPatch(ax4, stageAge(isNat), slopeUp(isNat),   slopeUpSD(isNat),   colUp,   0.16);
pDownB = plot(ax4, stageAge(isNat), slopeDown(isNat), [lineDown 'o'], 'Color', colDown, 'LineWidth', lwReg, ...
    'MarkerFaceColor','white', 'MarkerEdgeColor',colDown, 'MarkerSize',msReg);
pUpB = plot(ax4, stageAge(isNat), slopeUp(isNat), [lineUp 'o'], 'Color', colUp, 'LineWidth', lwReg, ...
    'MarkerFaceColor','white', 'MarkerEdgeColor',colUp, 'MarkerSize',msReg);
pZero4 = yline(ax4,0,'--','Color',colZero,'LineWidth',1.0);
plot(ax4, stageAge(is19), slopeDown(is19), 's', 'Color',colDown, 'LineWidth',1.1, 'MarkerFaceColor','white', 'MarkerSize',5.6,'HandleVisibility','off');
plot(ax4, stageAge(is19), slopeUp(is19),   's', 'Color',colUp,   'LineWidth',1.1, 'MarkerFaceColor','white', 'MarkerSize',5.6,'HandleVisibility','off');
pStage19B_reg = plot(ax4, NaN, NaN, 's', ...
    'Color',[0.25 0.25 0.25],'LineWidth',1.1,'MarkerFaceColor','white','MarkerSize',5.8);
xlim(ax4,[xMin xMax]); ylim(ax4,ylSlopeReg); xticks(ax4,xt); xticklabels(ax4,compose('%d',xt));
xlabel(ax4,'Year AD','FontName',fontName,'FontSize',fontLabel);
text(ax4,0.03,0.95,'(d)','Units','normalized','FontWeight','bold','FontSize',fontPanel,'VerticalAlignment','top');

set(ax4,'FontName',fontName,'FontSize',fontAxis,'LineWidth',0.75,'Layer','top','Box','on');

%% local functions

end

function [mu,n] = localBinMean(rk,v,edges)
    rk = double(rk(:)); v = double(v(:));
    ok = isfinite(rk) & isfinite(v);
    b = discretize(rk(ok), edges);
    vv = v(ok);
    mu = nan(1,numel(edges)-1); n = zeros(1,numel(edges)-1);
    for j = 1:numel(mu)
        x = vv(b==j);
        n(j) = numel(x);
        if n(j) > 0, mu(j) = mean(x,'omitnan'); end
    end
end

function [m,sd,n] = localSummarize(A,idx)
    x = A(:,idx);
    m = mean(x,2,'omitnan');
    sd = std(x,0,2,'omitnan');
    n = sum(isfinite(x),2);
    sd(n<=1) = NaN;
end

function localAddSDPatch(ax, x, m, s, col, alphaVal)
    ok = isfinite(x) & isfinite(m) & isfinite(s);
    if sum(ok) >= 2
        xx = x(ok); mm = m(ok); ss = s(ok);
        patch(ax, [xx; flipud(xx)], [mm-ss; flipud(mm+ss)], col, ...
            'FaceAlpha',alphaVal, 'EdgeColor','none', 'HandleVisibility','off');
    end
end

function localAddStageLabels(ax, stageAge, stages, yl, fontName, fontStage, fontLabel)
    yr = yl(2)-yl(1);
    for i = 1:numel(stages)
        text(ax, stageAge(i), yl(2)+0.020*yr, sprintf('%d',stages(i)), ...
            'HorizontalAlignment','center','VerticalAlignment','bottom', ...
            'FontName',fontName,'FontSize',fontStage,'Clipping','off');
    end
    text(ax,0.50,1.12,'Fisk stage', 'Units','normalized', ...
        'HorizontalAlignment','center', 'VerticalAlignment','bottom', ...
        'FontName',fontName, 'FontSize',fontLabel, ...
        'Color',[0.25 0.25 0.25], 'Clipping','off');
end
