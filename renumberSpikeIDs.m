function [spikeIDs, spike_ts] =...
    renumberSpikeIDs(Robs_strct, spkDataXline, trial, stimTiming, isTrialOfInterest)

% Need to do this in case ther are multiple arrays:
clusterIDs = cellfun(@(x) vertcat(x{:}), num2cell([spkDataXline.spk_clusters_cellArray], 2), 'UniformOutput', false);
spike_times_cellArray = cellfun(@(x) vertcat(x{:}), num2cell([spkDataXline.spk_times_cellArray], 2), 'UniformOutput', false);

clusterIDs = vertcat(clusterIDs{2*find(isTrialOfInterest)});
spike_ts_raw = vertcat(spike_times_cellArray{2*find(isTrialOfInterest)});
% 
% 
% clusterIDs = cellfun(@(x) vertcat(x(2*find(isTrialOfInterest))), ...
%     clusterIDs, 'UniformOutput', false);
% 
% 
% spike_ts_raw = cellfun(@(x) vertcat(x{2*find(isTrialOfInterest)}),...
%     {spkDataXline.spk_times_cellArray}, 'UniformOutput', false);
% 

all_clusterIDs =  [Robs_strct.SU_clusters; Robs_strct.MU_clusters];

%clusterIDs = vertcat(clusterIDs{:});

%spike_ts_raw = vertcat(spike_ts_raw{:});

trialStart = stimTiming.stimStartTimes(:);

stimDur = [trial(isTrialOfInterest).m_fStimulusON_MS]'/1e3;

cum_time = [0; cumsum(stimDur(2:end))];

spike_ts_unsorted = cellfun(@(spk_ts, start, t) spk_ts - start + t,...
    spike_times_cellArray(2*find(isTrialOfInterest)),...
    num2cell(stimTiming.stimStartTimes(isTrialOfInterest)),...
    num2cell(cum_time), 'UniformOutput', false);

spike_ts_unsorted =vertcat(spike_ts_unsorted{:});

[~,spikeIDs_unsorted] = ismember(clusterIDs, all_clusterIDs);

assert(all(spikeIDs_unsorted > 0), 'Some spike cluster IDs were not found in Robs_strct.');

[spikeIDs, sortBySpikeID] = sort(spikeIDs_unsorted);
spike_ts = spike_ts_unsorted(sortBySpikeID);


% Validate

% All of the spike times of spikeID i should be a subset of spike times of
% corresponded cluster from kilosort/phy
% 

for i = 1:numel(all_clusterIDs)
    assert(all(spike_ts_raw(spikeIDs_unsorted == i) == spike_ts_raw(clusterIDs == all_clusterIDs(i))));
end



end


% %% OLD VERSION
% clusterIDs= cellfun(@(x) vertcat(x{2:2:end}),...
%     {spkDataXline.spk_clusters_cellArray}, 'UniformOutput', false);
% clusterIDs = transpose(vertcat(clusterIDs{:}));
% clusterIDs = vertcat(clusterIDs);
% 
% %spike_ts
% spike_ts_raw = cellfun(@(x) vertcat(x{2:2:end}),...
%     {spkDataXline.spk_times_cellArray}, 'UniformOutput', false);
% spike_ts_raw = transpose(vertcat(spike_ts_raw{:}));
% spike_ts_raw = vertcat(spike_ts_raw);
% 
% % this will get you spike times relative to trial start, ie in range 0 to 4:
% trlsecs =  unique([trial(isTrialOfInterest).m_fStimulusON_MS])/1e3; % 12/24: added (isTrialOfInterest) but still need to make sure this is OK
% 
% 
% trialStart = stimTiming.stimStartTimes(:);
% trialStop  = stimTiming.stimStopTimes(:);
% spike_ts_raw = spike_ts_raw(:);
% 
% 
% trialIdx = discretize(spike_ts_raw, [trialStart; inf]);
% valid = ~isnan(trialIdx) & trialIdx >= 1 & trialIdx <= numel(trialStart);
% valid2 = false(size(valid));
% valid2(valid) = spike_ts_raw(valid) >= trialStart(trialIdx(valid)) & ...
%     spike_ts_raw(valid) <= trialStop(trialIdx(valid));
% valid = valid & valid2;
% assert(all(valid));
% 
% spike_ts_raw = spike_ts_raw(valid);
% trialIdx     = trialIdx(valid);
% spike_ts     = spike_ts_raw - trialStart(trialIdx) + (trialIdx - 1) * trlsecs;
% 
% %% remap cluster ids from 1 to number of clusters
% 
% % 1 if spike happened ont rial of interest, 0 otherwise
% 
% % spk_times_cellArray = [spkDataXline.spk_times_cellArray];
% % 
% % 
% % spk_times_cellArray_concatenated= cell(size(spk_times_cellArray,1), 1);
% % for i = 1:size(spk_times_cellArray,1)
% %     spk_times_cellArray_concatenated{i} = vertcat(spk_times_cellArray{i,:});
% % end
% 
% 
% %spikeOnTrialOfInterest_bool = repelem(isTrialOfInterest, cellfun(@numel,spk_times_cellArray_concatenated(2:2:end)));
% 
% % Build one selection flag per spike, concatenated batch by batch.
% maskByBatch = cell(numel(spkDataXline), 1);
% 
% for a = 1:numel(spkDataXline)
%     counts = cellfun(@numel, ...
%         spkDataXline(a).spk_times_cellArray(2:2:end));
% 
%     maskByBatch{a} = repelem(isTrialOfInterest(:), counts(:));
% end
% 
% spikeOnTrialOfInterest_bool = vertcat(maskByBatch{:});
% 
% uniqueClusterIDs = [Robs_strct.SU_clusters; Robs_strct.MU_clusters];
% 
% % 1st clusterID of uniqueClusterIDs becomes 1, 2nd becomes 2, etc.
% 
% try
%     spikeIDs_unsorted = transpose(accumarray(transpose(1:numel(clusterIDs)), clusterIDs', [], @(x) find(uniqueClusterIDs==x)));
%     [spikeIDs, sortBySpikeID] = sort(spikeIDs_unsorted);
%     spikeOnTrialsOfInterest_bool_sorted = spikeOnTrialOfInterest_bool(sortBySpikeID);
%     spike_ts_sorted = transpose(spike_ts(sortBySpikeID));
% 
%     %% now, only include spikes_ts and spikeIDs that occurred during trials of interest
% 
%     % we have list of spike times in order (spike_ts_raw), and a list of
%     % stim/trial start and stop times (stimTiming), and the a boolean vector indexing trials
%     % of interest (isTrialOfInterest)
% 
%     spike_ts_sorted_OnTrialsOfInterest = transpose(spike_ts_sorted(spikeOnTrialsOfInterest_bool_sorted));
%     spikeIDs_OnTrialsOfInterest = spikeIDs(spikeOnTrialsOfInterest_bool_sorted);
% catch ME
%     warning(ME.message)
%     spike_ts_sorted_OnTrialsOfInterest = [];
%     spikeIDs_OnTrialsOfInterest = [];
% end



