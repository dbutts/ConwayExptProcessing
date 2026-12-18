function B = KofikoPlexonStrobesLinReg(g_strcts, plexon_fname)


% Read kofiko strobes from plexon and kofiko files
[events.count, events.timeStamps, events.strobeNumber] = plx_event_ts(plexon_fname, 257);

kofikoSyncStrobesTS = transpose(g_strcts.g_strctDAQParams.LastStrobe.TimeStamp(g_strcts.g_strctDAQParams.LastStrobe.Buffer == g_strcts.g_strctSystemCodes.m_iSync));
plexonSyncStrobesTS = events.timeStamps(events.strobeNumber == g_strcts.g_strctSystemCodes.m_iSync);


kofikoJuiceOnTS = transpose(g_strcts.g_strctDAQParams.LastStrobe.TimeStamp(g_strcts.g_strctDAQParams.LastStrobe.Buffer == g_strcts.g_strctSystemCodes.m_iJuiceON));
kofikoJuiceOffTS = transpose(g_strcts.g_strctDAQParams.LastStrobe.TimeStamp(g_strcts.g_strctDAQParams.LastStrobe.Buffer == g_strcts.g_strctSystemCodes.m_iJuiceOFF));

plexonJuiceOnTS = events.timeStamps(events.strobeNumber == g_strcts.g_strctSystemCodes.m_iJuiceON);
plexonJuiceOffTS = events.timeStamps(events.strobeNumber == g_strcts.g_strctSystemCodes.m_iJuiceOFF);




if numel(kofikoSyncStrobesTS) == numel(plexonSyncStrobesTS)

    % Linear regression to get kofiko time stamps into plexon time
    B = [ones(size(kofikoSyncStrobesTS)) kofikoSyncStrobesTS]\plexonSyncStrobesTS;

else
    warning('Synchronizing based on juice times')
    % Juice ON synchronization

    kofikoJuiceON_diff = diff(kofikoJuiceOnTS);
    plexonJuiceON_diff = diff(plexonJuiceOnTS);

    % pad if necessary

    if numel(kofikoJuiceON_diff) > numel(plexonJuiceON_diff)
        plexonJuiceON_diff = [plexonJuiceON_diff; zeros(numel(kofikoJuiceON_diff) - numel(plexonJuiceON_diff),1)];
    elseif numel(plexonJuiceON_diff) > numel(kofikoJuiceON_diff)
        kofikoJuiceON_diff = [kofikoJuiceON_diff; zeros(numel(plexonJuiceON_diff) - numel(kofikoJuiceON_diff),1)];
    end

    [c,lags] = xcorr(kofikoJuiceON_diff, plexonJuiceON_diff);

    best_lag = lags(c==max(c));

    kofikoJuiceOnTS_shifted = circshift(kofikoJuiceOnTS, -best_lag);

    kofikoJuiceOnTS_matched = kofikoJuiceOnTS_shifted(1:min([numel(kofikoJuiceOnTS), numel(plexonJuiceOnTS)]));
    plexonJuiceOnTS_matched = plexonJuiceOnTS(1:min([numel(kofikoJuiceOnTS), numel(plexonJuiceOnTS)]));

    Bon = [ones(size(kofikoJuiceOnTS_matched)) kofikoJuiceOnTS_matched]\plexonJuiceOnTS_matched;

    % Juice OFF sync

    kofikoJuiceOFF_diff = diff(kofikoJuiceOffTS);
    plexonJuiceOFF_diff = diff(plexonJuiceOffTS);

    % pad if necessary

    if numel(kofikoJuiceOFF_diff) > numel(plexonJuiceOFF_diff)
        plexonJuiceOFF_diff = [plexonJuiceOFF_diff; zeros(numel(kofikoJuiceOFF_diff) - numel(plexonJuiceOFF_diff),1)];
    elseif numel(plexonJuiceOFF_diff) > numel(kofikoJuiceOFF_diff)
        kofikoJuiceOFF_diff = [kofikoJuiceOFF_diff; zeros(numel(plexonJuiceOFF_diff) - numel(kofikoJuiceOFF_diff),1)];
    end

    [c,lags] = xcorr(kofikoJuiceOFF_diff, plexonJuiceOFF_diff);

    best_lag = lags(c==max(c));

    kofikoJuiceOffTS_shifted = circshift(kofikoJuiceOffTS, -best_lag);

    kofikoJuiceOffTS_matched = kofikoJuiceOffTS_shifted(1:min([numel(kofikoJuiceOffTS), numel(plexonJuiceOffTS)]));
    plexonJuiceOffTS_matched = plexonJuiceOffTS(1:min([numel(kofikoJuiceOffTS), numel(plexonJuiceOffTS)]));

    Boff = [ones(size(kofikoJuiceOffTS_matched)) kofikoJuiceOffTS_matched]\plexonJuiceOffTS_matched;

    B = mean([Bon, Boff],2);


end