function plotSamplingDistribution()
% Plotting function; displays figures without writing files.


%% SETTINGS
stages = 3:19;             % Stage 20 (modern reference) excluded
rkView = [300 1500];       % sampling inclusion range; RK < 700 retained
yPlotLim = [300 1600];      % extra headroom for in-panel labels; does NOT change sample inclusion
outName = 'Fisk_sampling_RK_distribution_2x2_inpanel';
% Colors: one per archive, less saturated so overlapping dots stay legible
colors = [0.23 0.43 0.69;   % width
          0.82 0.35 0.26;   % fill
          0.70 0.54 0.13;   % bar
          0.51 0.34 0.64];  % other
labels = {'Width (bend/feature)', 'Channel fill (bend)', ...
          'Point bar (polygon)', 'Other deposits (polygon)'};
% Plot design
pointSize = 12;
pointAlpha = 0.24;
jitterWidth = 0.28;  % horizontal position jitter (no changes in RK)
summaryLineWidth = 2.1;
medianTickHalfWidth = 0.19;

%% FIND PROJECT
here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
root = here;
while ~isfolder(fullfile(root,'data_processed'))
    next = fileparts(root);
    if strcmp(next,root)
        root = uigetdir(pwd,'Select Fisk Map project root');
        if isequal(root,0), error('Project root not selected'); end
        break
    end
    root = next;
end
proc = fullfile(root,'data_processed');


%% READ EXACT SOURCES USED IN SPATIAL FIGURES
S = load(fullfile(proc,'width_depth_clean.mat'),'WD');
assert(isfield(S,'WD') && isfield(S.WD,'width') && isfield(S.WD,'depth'), ...
    'Expected WD.width and WD.depth in width_depth_clean.mat');
W = S.WD.width;
F = S.WD.depth;
S = load(fullfile(proc,'bar_thickness_clean.mat'),'BT');
B = S.BT.polygon_fisk;
S = load(fullfile(proc,'other_depth_clean.mat'),'OD');
O = S.OD.polygons;

% Stage information MUST exist for a stage-resolved coverage plot.
% Reject absent fields instead of silently pooling unmatched stages.
rks = { ...
    getnum(W,{'RK_km','rk_km'},true), ...
    getnum(F,{'RK_km','rk_km'},true), ...
    getnum(B,{'RK_km','rk_km'},true), ...
    getnum(O,{'RK_km','rk_km'},true)};
stageAliases = {'stage','stage_num3','stage_num3_2', ...
    'fisk_stage','stage_fisk','Stage','FiskStage'};
sts = cell(1,4);
for k=1:4
    src = {W,F,B,O};
    sts{k} = getnum(src{k},stageAliases,k~=4);
    if isempty(sts{k})
        warning('%s has no stage field: omitted (not assigned arbitrary stages).',labels{k});
        rks{k} = [];
        sts{k} = [];
    end
end

% Count and export; preserve all valid aggregated features, including
% stage-specific n=1 and n=2 (unlike CV calculation).
nStage = numel(stages);
counts = zeros(nStage,4);
rkLo = nan(nStage,4);
rkMed = nan(nStage,4);
rkHi = nan(nStage,4);
rows = {};

for k=1:4
    rk = rks{k}(:);
    st = sts{k}(:);
    assert(numel(rk)==numel(st),'RK and stage lengths differ for %s',labels{k});
    valid = isfinite(rk)&isfinite(st)&rk>=rkView(1)&rk<=rkView(2) & ...
        ismember(round(st),stages);
    rk = rk(valid); st=round(st(valid));
    rks{k}=rk; sts{k}=st;
    for j=1:nStage
        rr=rk(st==stages(j));
        counts(j,k)=numel(rr);
        if ~isempty(rr)
            rkLo(j,k)=min(rr);
            rkMed(j,k)=median(rr);
            rkHi(j,k)=max(rr);
        end
    end
    for j=1:numel(rk)
        rows(end+1,:)={string(labels{k}),st(j),rk(j)}; %#ok<SAGROW>
    end
end

TT = table(stages(:),counts(:,1),counts(:,2),counts(:,3),counts(:,4), ...
    'VariableNames',{'FiskStage','N_width','N_fill','N_bar','N_other'});

TObs = cell2table(rows,'VariableNames',{'Archive','FiskStage','RK_km'});

disp(TT)

%% PLOT: compact 2x2 layout to combine with a portrait-format map
fig = figure('Color','w','Position',[90 50 1050 785]);
t = tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
rng(42); % reproducible horizontal jitter; RK stays unchanged

for k=1:4
    ax = nexttile(t,k);
    hold(ax,'on');
    rk = rks{k};
    st = sts{k};
    color = colors(k,:);

    % One transparent dot = one aggregated bend or polygon.
    % This keeps visible gaps and clusters that a boxchart hides.
    if ~isempty(rk)
        xx = double(st) + (rand(size(st))-0.5)*jitterWidth;
        scatter(ax,xx,rk,pointSize,color,'filled', ...
            'MarkerFaceAlpha',pointAlpha, ...
            'MarkerEdgeAlpha',0,'HandleVisibility','off');
    end

    % Add 10th-90th percentile span + median at each stage.
    % For N < 3, only show median as a short tick, and points themselves.
    for j=1:nStage
        rj = rk(st==stages(j));
        if isempty(rj), continue; end
        mid = median(rj);
        if numel(rj)>=3
            ci = prctile(rj,[10 90]);
            plot(ax,[stages(j) stages(j)],ci,'-', ...
                'Color',color,'LineWidth',summaryLineWidth, ...
                'HandleVisibility','off');
            plot(ax,stages(j)+[-0.11 0.11],ci(1)*[1 1],'-', ...
                'Color',color,'LineWidth',0.85,'HandleVisibility','off');
            plot(ax,stages(j)+[-0.11 0.11],ci(2)*[1 1],'-', ...
                'Color',color,'LineWidth',0.85,'HandleVisibility','off');
        end
        % Black median bar visually distinct from colored P10-P90.
        plot(ax,stages(j)+medianTickHalfWidth*[-1 1],mid*[1 1], ...
            'k-','LineWidth',1.7,'HandleVisibility','off');
    end

    yline(ax,700,':','Color',[.48 .48 .48], ...
        'LineWidth',1.0,'HandleVisibility','off');
    xlim(ax,[stages(1)-0.5 stages(end)+0.5]);
    ylim(ax,yPlotLim);
    set(ax,'XTick',3:2:19,'YTick',400:200:1400, ...
        'TickDir','in','FontName','Arial','FontSize',10,'LineWidth',0.8, ...
        'Box','on','Layer','top');
    % Top row: omit stage labels; right column: omit duplicated RK labels.
    if k<=2
        set(ax,'XTickLabel',[]);
    else
        xlabel(ax,'Fisk stage','FontSize',12);
    end
    if mod(k,2)==1
        ylabel(ax,'RK (km)','FontSize',11);
    else
        set(ax,'YTickLabel',[]);
    end
    % Compact panel index INSIDE axes (no subplot title).
    text(ax,0.025,0.975,sprintf('(%c)',char('a'+k-1)), ...
        'Units','normalized','HorizontalAlignment','left', ...
        'VerticalAlignment','top','FontName','Arial', ...
        'FontSize',12,'FontWeight','bold','Color',[0 0 0]);
    grid(ax,'off');
    % Small total N for each archive; per-stage N is in exported CSV.
    text(ax,0.975,0.975,sprintf('N = %d',numel(rk)), ...
        'Units','normalized','HorizontalAlignment','right', ...
        'VerticalAlignment','top','FontName','Arial', ...
        'FontSize',10,'Color',[.37 .37 .37]);
end

% Save a tiny legend to the command window, not as an intrusive axes legend.
fprintf('\nFigure symbols: transparent dot = one aggregated bend/polygon;\n');
fprintf('colored vertical line = P10-P90 RK; black tick = median RK.\n');
fprintf('Dotted horizontal line = RK 700 km.\n');




%% LOCAL FUNCTION

end

function x=getnum(T,aliases,required)
    x=[];
    if istable(T)
        names=T.Properties.VariableNames;
        for j=1:numel(aliases)
            i=find(strcmpi(names,aliases{j}),1);
            if ~isempty(i)
                v=T.(names{i});
                if isnumeric(v),x=double(v(:));
                else,x=str2double(string(v(:)));end
                return
            end
        end
    elseif isstruct(T)
        names=fieldnames(T);
        for j=1:numel(aliases)
            i=find(strcmpi(names,aliases{j}),1);
            if ~isempty(i)
                v={T.(names{i})}';
                if all(cellfun(@(q)isnumeric(q)&&isscalar(q),v))
                    x=cellfun(@double,v);
                else
                    x=str2double(string(v));
                end
                x=x(:);
                return
            end
        end
    end
    if required
        error('Could not find any of [%s] in archive.',strjoin(aliases,', '));
    end
end
