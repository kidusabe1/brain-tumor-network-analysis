function paths = resultFolders()
% Create the shared output folders for the network analysis and both reports.
root = fullfile(fileparts(fileparts(mfilename('fullpath'))),'results');
paths.qc = fullfile(root,'01_Quality_Control');
paths.metrics = fullfile(root,'02_Network_Metrics');
paths.richClub = fullfile(root,'03_Rich_Club');
paths.lesioning = fullfile(root,'04_Lesioning');
paths.correlations = fullfile(root,'05_Correlations');
paths.figures = fullfile(root,'06_Figures');
paths.summary = fullfile(root,'07_Summary');
paths.intermediate = fullfile(root,'08_Intermediate_Data');
paths.brainnet = fullfile(root,'09_BrainNet');
folders = struct2cell(paths);
for i = 1:numel(folders)
    if ~isfolder(folders{i}), mkdir(folders{i}); end
end
end
