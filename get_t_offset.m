function t_offset_sec = get_t_offset(previousPlexonFiles)

    % Ensure input is a cell array of filenames
    if ischar(previousPlexonFiles) || isstring(previousPlexonFiles)
        previousPlexonFiles = cellstr(previousPlexonFiles);
    end

    t_offset_sec = 0;

    for p = 1:numel(previousPlexonFiles)

        plexon_fname = previousPlexonFiles{p};

        pl2 = PL2ReadFileIndex(plexon_fname);
        fs = pl2.SpikeChannels{1}.SamplesPerSecond;

        numDigitsInLastSpkChan = ceil(log10(length(pl2.SpikeChannels)));

        [~,n,ts,fn,ad] = plx_ad_v(plexon_fname, ...
            ['SPKC' num2str(1, ['%0' num2str(numDigitsInLastSpkChan) '.f'])]);

        t_offset_sec = t_offset_sec + n / fs;

    end
end