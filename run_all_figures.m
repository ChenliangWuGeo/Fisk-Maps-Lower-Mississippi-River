function report = run_all_figures()
%RUN_ALL_FIGURES Display all included figures without writing files.
% MATLAB R2025b; run from any working directory.
root = fileparts(mfilename('fullpath'));
oldPath = path;
restorePath = onCleanup(@() path(oldPath)); 
addpath(genpath(fullfile(root,'scripts')));
plots = {@plotSpatialDepthWidth, @plotSpatialSinuositySlope, ...
    @plotSpatialCutoff, @plotTemporalDepthWidth, ...
    @plotTemporalSinuositySlope, @plotTemporalCutoff, ...
    @plotSamplingDistribution};
report = struct('name',cell(numel(plots),1),'success',false,'message','');
for k = 1:numel(plots)
    report(k).name = func2str(plots{k});
    fprintf('\n--- %s ---\n',report(k).name);
    try
        plots{k}();
        report(k).success = true;
    catch ME
        report(k).message = getReport(ME,'extended','hyperlinks','off');
        warning('Fisk:FigureFailed','%s failed: %s',report(k).name,ME.message);
    end
end
fprintf('\nDisplayed figures for %d of %d plotting functions.\n',sum([report.success]),numel(report));
if ~all([report.success])
    fprintf('Inspect the returned report for details of unsuccessful functions.\n');
end
end
