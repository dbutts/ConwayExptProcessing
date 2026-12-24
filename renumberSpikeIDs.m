function [spikeIDs_OnTrialsOfInterest, spike_ts_sorted_OnTrialsOfInterest] = renumberSpikeIDs(Robs_strct, spkDataXline, trial, stimTiming, isTrialOfInterest)

clusterIDs= cellfun(@(x) vertcat(x{2:2:end}),...
    {spkDataXline.spk_clusters_cellArray}, 'UniformOutput', false);
clusterIDs = transpose(vertcat(clusterIDs{:}));
clusterIDs = vertcat(clusterIDs);

%spike_ts
spike_ts_raw = cellfun(@(x) vertcat(x{2:2:end}),...
    {spkDataXline.spk_times_cellArray}, 'UniformOutput', false);
spike_ts_raw = transpose(vertcat(spike_ts_raw{:}));
spike_ts_raw = vertcat(spike_ts_raw);

% this will get you spike times relative to trial start, ie in range 0 to 4:
trlsecs = unique([trial.m_fStimulusON_MS])/1e3;
trialStart = stimTiming.stimStartTimes(:);
trialStop  = stimTiming.stimStopTimes(:);
spike_ts_raw = spike_ts_raw(:);

trialIdx = discretize(spike_ts_raw, [trialStart; inf]);

valid = ~isnan(trialIdx) & trialIdx >= 1 & trialIdx <= numel(trialStart);

valid2 = false(size(valid));
valid2(valid) = spike_ts_raw(valid) >= trialStart(trialIdx(valid)) & ...
    spike_ts_raw(valid) <= trialStop(trialIdx(valid));

valid = valid & valid2;

spike_ts_raw = spike_ts_raw(valid);
trialIdx     = trialIdx(valid);
spike_ts     = spike_ts_raw - trialStart(trialIdx) + (trialIdx - 1) * trlsecs;

%% remap cluster ids from 1 to number of clusters

% 1 if spike happened ont rial of interest, 0 otherwise

spk_times_cellArray = [spkDataXline.spk_times_cellArray];

spk_times_cellArray_concatenated= cell(size(spk_times_cellArray,1), 1);
for i = 1:size(spk_times_cellArray,1)
    spk_times_cellArray_concatenated{i} = vertcat(spk_times_cellArray{i,:});
end

spikeOnTrialOfInterest_bool = repelem(isTrialOfInterest, cellfun(@numel,spk_times_cellArray_concatenated(2:2:end)));

uniqueClusterIDs = [Robs_strct.SU_clusters; Robs_strct.MU_clusters];

% 1st clusterID of uniqueClusterIDs becomes 1, 2nd becomes 2, etc.

try
    spikeIDs_unsorted = transpose(accumarray(transpose(1:numel(clusterIDs)), clusterIDs', [], @(x) find(uniqueClusterIDs==x)));
    [spikeIDs, sortBySpikeID] = sort(spikeIDs_unsorted);
    spikeOnTrialsOfInterest_bool_sorted = spikeOnTrialOfInterest_bool(sortBySpikeID);
    spike_ts_sorted = transpose(spike_ts(sortBySpikeID));

    %% now, only include spikes_ts and spikeIDs that occurred during trials of interest

    % we have list of spike times in order (spike_ts_raw), and a list of
    % stim/trial start and stop times (stimTiming), and the a boolean vector indexing trials
    % of interest (isTrialOfInterest)

    spike_ts_sorted_OnTrialsOfInterest = transpose(spike_ts_sorted(spikeOnTrialsOfInterest_bool_sorted));
    spikeIDs_OnTrialsOfInterest = spikeIDs(spikeOnTrialsOfInterest_bool_sorted);
catch ME
    warning(ME.message)
    spike_ts_sorted_OnTrialsOfInterest = [];
    spikeIDs_OnTrialsOfInterest = [];
end

end