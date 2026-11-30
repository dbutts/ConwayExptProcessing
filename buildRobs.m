function Robs_strct = buildRobs(spkDataXline, stimTiming,upSampleFactor)

% create by spkData = organizeSpikeDataByTrial(stimIntervals,plexon_fname, ks_path)

% input must be either spkData.spkDataOnline or spkData.spkDataffline
if nargin < 3
    upSampleFactor = 1;
end

stimStartTimes = stimTiming.stimStartTimes;
stimStopTimes = stimTiming.stimStopTimes;
numFrames = upSampleFactor * stimTiming.numFrames;
num_arrays = numel(spkDataXline);
arrayLabels = {spkDataXline.arrayLabel};

stimFrameBinEdges = cellfun(@(startTime, stopTime, nFrames) linspace(startTime, stopTime, nFrames+1), ...
    num2cell(stimStartTimes), ...
    num2cell(stimStopTimes),...
    num2cell(numFrames), 'UniformOutput', false);

% for each unit, bin spike times by frame bins to get spikes it produced on
% each framex

SU_clusters = cell(1, num_arrays);
MU_clusters = cell(1, num_arrays);
SU_chans = cell(1, num_arrays);
MU_chans = cell(1, num_arrays);
SU_arrays = cell(1, num_arrays);
MU_arrays = cell(1, num_arrays);

RobsSU = cell(1,num_arrays);
RobsMU = cell(1, num_arrays);
array_num = 1;
for a = 1:num_arrays

    %spk_clusters_ontrialsOfInterest = vertcat(spkDataXline(a).spk_clusters_cellArray{2*idx});
    %SU_clusters_ontrialsOfInterest = spk_clusters_ontrialsOfInterest(ismember(spk_clusters_ontrialsOfInterest, spkDataXline(a).SU_clusters));
    %MU_clusters_ontrialsOfInterest = spk_clusters_ontrialsOfInterest(ismember(spk_clusters_ontrialsOfInterest, spkDataXline(a).MU_clusters));

    % SU_clusters{a} = unique(SU_clusters_ontrialsOfInterest);
    % MU_clusters{a} = unique(MU_clusters_ontrialsOfInterest);

    SU_clusters{a} = spkDataXline(a).SU_clusters;
    MU_clusters{a} = spkDataXline(a).MU_clusters;
    % 
    % SU_chans{a} = spkDataXline(a).SU_chans(ismember(SU_clusters{a}, spkDataXline(a).SU_clusters));
    % MU_chans{a} = spkDataXline(a).MU_chans(ismember(MU_clusters{a}, spkDataXline(a).MU_clusters));

     SU_chans{a} = spkDataXline(a).SU_chans;
     MU_chans{a} = spkDataXline(a).MU_chans;
    nSU = numel(SU_clusters{a});
    nMU = numel(MU_clusters{a});
    SU_arrays{a} = repmat(array_num, nSU,1);
    MU_arrays{a} = repmat(array_num, nMU,1);

    all_clusters = [SU_clusters{a}; MU_clusters{a}];

    Robs = zeros(numel(all_clusters),sum(numFrames), 'int8');
    for unit= 1:numel(all_clusters)
        unitID = all_clusters(unit);
        foo = cellfun(@(spk,clust,frameBins) histcounts(spk(clust==unitID), frameBins),...
            spkDataXline(a).spk_times_cellArray(2:2:end),...
            spkDataXline(a).spk_clusters_cellArray(2:2:end),...
            stimFrameBinEdges, 'UniformOutput',false);
        Robs(unit,:) = int8([foo{:}]);
    end

    RobsSU{a} = Robs(1:nSU,:);
    RobsMU{a} = Robs(nSU+1 : nSU + nMU,:);

    if a < num_arrays
        if strcmpi(arrayLabels{a}, arrayLabels{a+1})
        else
            array_num = array_num+ 1;
        end
    end

end

Robs_strct.Robs = [vertcat(RobsSU{:}); vertcat(RobsMU{:})];
Robs_strct.SU_clusters = vertcat(SU_clusters{:});
Robs_strct.MU_clusters = vertcat(MU_clusters{:});
Robs_strct.SU_chans = vertcat(SU_chans{:});
Robs_strct.MU_chans = vertcat(MU_chans{:});
Robs_strct.SU_arrays = vertcat(SU_arrays{:});
Robs_strct.MU_arrays = vertcat(MU_arrays{:});

end
