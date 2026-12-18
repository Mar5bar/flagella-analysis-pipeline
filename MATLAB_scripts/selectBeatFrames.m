function beats = selectBeatFrames(timestamps, period, filledFrameMask, numBeatsLong)
%SELECTBEATFRAMES Choose frame ranges covering one beat, several beats, and every beat.
%
%   beats = selectBeatFrames(timestamps, period, filledFrameMask, numBeatsLong)
%
%   framesPerBeat is the number of frames in [t0, t0 + period). The single
%   beat is the first run of framesPerBeat frames containing no filled-in
%   frames (or the fewest, if there is none). The multiple-beat range has
%   numBeatsLong beats from the same start, moved back if it runs past the
%   end. The recording is also divided into consecutive beats aligned with
%   the single beat, for per-beat statistics.
%
%   Returns a struct with fields
%     framesPerBeat, isShort (fewer than numBeatsLong beats),
%     singleBeatAvailable, multiBeatAvailable,
%     singleBeatRange, multiBeatRange (empty when unavailable),
%     beatStarts (first frame of each whole beat) and
%     beatHasFilledFrames (logical, one per beat).

    numFrames = numel(timestamps);
    filledFrameMask = filledFrameMask(:);
    framesPerBeat = find(timestamps - timestamps(1) < period, 1, 'last');
    if isempty(framesPerBeat) || ~isfinite(period)
        framesPerBeat = NaN;
    end
    beats.framesPerBeat = framesPerBeat;

    beats.singleBeatAvailable = framesPerBeat >= 3 && framesPerBeat <= numFrames;
    beats.multiBeatAvailable = beats.singleBeatAvailable && numBeatsLong*framesPerBeat <= numFrames;
    beats.isShort = ~beats.multiBeatAvailable;
    beats.singleBeatRange = [];
    beats.multiBeatRange = [];
    beats.beatStarts = [];
    beats.beatHasFilledFrames = false(0, 1);
    if ~beats.singleBeatAvailable
        return
    end

    % filledCount(i) is the number of filled frames in i : i+framesPerBeat-1.
    filledCount = conv(double(filledFrameMask), ones(framesPerBeat, 1), 'valid');
    startFrame = find(filledCount == 0, 1, 'first');
    if isempty(startFrame)
        [~, startFrame] = min(filledCount);
    end
    beats.singleBeatRange = startFrame + (0:framesPerBeat-1);

    if beats.multiBeatAvailable
        lastFrame = min(numFrames, startFrame + numBeatsLong*framesPerBeat - 1);
        beats.multiBeatRange = (lastFrame - numBeatsLong*framesPerBeat + 1) : lastFrame;
    end

    firstStart = mod(startFrame - 1, framesPerBeat) + 1;
    beats.beatStarts = firstStart : framesPerBeat : numFrames - framesPerBeat + 1;
    beats.beatHasFilledFrames = filledCount(beats.beatStarts) > 0;
    beats.beatHasFilledFrames = beats.beatHasFilledFrames(:);
end
