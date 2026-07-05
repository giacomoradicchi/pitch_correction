function y = autotune(x, fs, scale, A4, F, Kf, retune_speed, pitch_range)
    % ==================
    % === Parameters ===
    % ==================

    arguments
        x 
        fs 
        scale (1, 1) string = "chromatic"           % default scale
        A4 (1, 1) double = 440                      % Hz (standard A4)
        F (1, 1) double = 2048                      % default frame length
        Kf (1, 1) double = 1024                     % default hop length between frames
        retune_speed (1, 1) double = 2 * Kf / fs    % default retune speed (twice as the hop length duration)
        pitch_range (1, 2) double = [80, 500]       % default pitch range  
    end
    
    % works with mono audio
    if size(x, 2) > 1 && size(x, 1) ~= 1
        x = x(:, 1);
    end
    x = x(:);
    
    % =================
    % ==== Scales =====
    % =================
    note_dict = dictionary( ...
        "chromatic",...
        {["C", "C#", "D", "D#", "E", "F", "F#", "G", "G#", "A", "A#", "B"]} ...
    );
    
    % major scales
    note_dict("C major")  = {["C", "D", "E", "F", "G", "A", "B"]};
    note_dict("C# major") = {["C#", "D#", "F", "F#", "G#", "A#", "C"]};
    note_dict("D major")  = {["D", "E", "F#", "G", "A", "B", "C#"]};
    note_dict("D# major") = {["D#", "F", "G", "G#", "A#", "C", "D"]};
    note_dict("E major")  = {["E", "F#", "G#", "A", "B", "C#", "D#"]};
    note_dict("F major")  = {["F", "G", "A", "A#", "C", "D", "E"]};
    note_dict("F# major") = {["F#", "G#", "A#", "B", "C#", "D#", "F"]};
    note_dict("G major")  = {["G", "A", "B", "C", "D", "E", "F#"]};
    note_dict("G# major") = {["G#", "A#", "C", "C#", "D#", "F", "G"]};
    note_dict("A major")  = {["A", "B", "C#", "D", "E", "F#", "G#"]};
    note_dict("A# major") = {["A#", "C", "D", "D#", "F", "G", "A"]};
    note_dict("B major")  = {["B", "C#", "D#", "E", "F#", "G#", "A#"]};
    
    % minor scales 
    note_dict("C minor")  = {["C", "D", "D#", "F", "G", "G#", "A#"]};
    note_dict("C# minor") = {["C#", "D#", "E", "F#", "G#", "A", "B"]};
    note_dict("D minor")  = {["D", "E", "F", "G", "A", "A#", "C"]};
    note_dict("D# minor") = {["D#", "F", "F#", "G#", "A#", "B", "C#"]};
    note_dict("E minor")  = {["E", "F#", "G", "A", "B", "C", "D"]};
    note_dict("F minor")  = {["F", "G", "G#", "A#", "C", "C#", "D#"]};
    note_dict("F# minor") = {["F#", "G#", "A", "B", "C#", "D", "E"]};
    note_dict("G minor")  = {["G", "A", "A#", "C", "D", "D#", "F"]};
    note_dict("G# minor") = {["G#", "A#", "B", "C#", "D#", "E", "F#"]};
    note_dict("A minor")  = {["A", "B", "C", "D", "E", "F", "G"]};
    note_dict("A# minor") = {["A#", "C", "C#", "D#", "F", "F#", "G#"]};
    note_dict("B minor")  = {["B", "C#", "D", "E", "F#", "G", "A"]};
    
    % execute tuning
    y = tune(x, fs, scale, note_dict, retune_speed, A4, F, Kf, pitch_range);
end

function y = tune(x, fs, scale, note_dict, retune_speed, A4, F, Kf, pitch_range)
    % ==================
    % === Parameters ===
    % ==================
    L = length(x);                                  % signal length
    window = hann(F, 'periodic');                   % window
    y = zeros(L, 1);                                % output initialization
    C = zeros(L, 1);                                % COLA normalization accumulator
    beta = get_beta_from_retune_speed( ...
        retune_speed, Kf, fs);                      % EMA smoothing factor for alpha
    gamma = 1;                                      % EMA state, no shift initially
    
    % ==================
    % ==== Process =====
    % ==================
    for ii = 1 : Kf : L 
        
        % frame extraction with zero padding if end of signal is reached
        if ii + F - 1 >= L
            frame = zeros(F, 1);
            valid_len = L - ii + 1;
            frame(1 : valid_len) = x(ii : L);
        else 
            frame = x(ii : ii + F - 1);
        end
    
        % 1. pitch detection 
        fd = pitch_detector(frame, fs, pitch_range(1), pitch_range(2));
        
        % 2. find pitch goal
        if fd > 0
            fg = find_closest_note(fd, note_dict(scale), note_dict, A4);
            alpha = fg / fd;            % raw pitch shift factor
            gamma = get_smooth_alpha(alpha, beta, gamma);
            frame = pitch_shifter(frame, gamma);
        end
        
        % 3. find best alignment lag for OLA phase coherence
        tau = 0;
        if ii ~= 1 
            tau = find_best_overlap_lag(y, frame, ii, fs, fd, Kf);
        end
        
        % multiplying frame by window function
        frame = frame .* window;
        
        % ==================
        % ====== OLA =======
        % ==================
        startIdx = ii + tau;
        endIdx = startIdx + F - 1;
        
        % check bounds to avoid index out of range
        if endIdx > L
            valid_len = L - startIdx + 1;
            y(startIdx : L) = y(startIdx : L) + frame(1 : valid_len);
            C(startIdx : L) = C(startIdx : L) + window(1 : valid_len);
        else
            y(startIdx : endIdx) = y(startIdx : endIdx) + frame;
            C(startIdx : endIdx) = C(startIdx : endIdx) + window;
        end
    end

    % ==================
    % ==== Normalize === <- COLA normalization
    % ==================

    y = y ./ max(C, eps);
end

%% Utils functions


function f = get_note_freq(note, octave, note_dict, A4) 
    notes = note_dict("chromatic");
    notes = notes{1};
    index = find(notes == note);
    f = A4 * 2^((index - 10)/12) * 2^(octave - 4);
end

function f = find_closest_note(pitch, selected_scale, note_dict, A4) 
    % ==================
    % === Parameters ===
    % ==================
    C0 = get_note_freq("C", 0, note_dict, A4);
    scale = selected_scale{1};
    num_notes = numel(scale);
    
    % we calculate the base octave (floor rounding)
    octave = floor(log2(pitch / C0));
    
    % ==================
    % ==== Compute =====
    % ==================
    % we preallocate array for TWO octaves to avoid boundary pitch errors
    % (e.g. pitch slightly below C4 shouldn't be snapped to B3)
    note_frequencies = zeros(1, num_notes * 2);
    
    % calculate all frequencies for the scale in current and next octave
    for ii = 1 : num_notes
        % current octave notes
        note_frequencies(ii) = get_note_freq(scale(ii), octave, note_dict, A4);
        % next octave notes
        note_frequencies(ii + num_notes) = get_note_freq(scale(ii), octave + 1, note_dict, A4);
    end
    
    % ==================
    % ===== Output =====
    % ==================
    % find the closest frequency across both octaves
    [~, index_closest_note] = min(abs(note_frequencies - pitch));
    
    % recycle the already computed frequency instead of calling the function again
    f = note_frequencies(index_closest_note);
end

function gamma = get_smooth_alpha(alpha, beta, previous_gamma)
    % ======================================
    % ===== Exponential Moving Average ====
    % ======================================

    % update EMA state with the new raw value
    gamma = (1 - beta) * previous_gamma + beta * alpha;
end

function beta = get_beta_from_retune_speed(ta, hop_length, fs) 
        
    deltaT = hop_length / fs;

    if (ta < deltaT) 
        error("Retune Speed cannot be less than " + deltaT); 
    end

    % using Ta = 4.6 tau (1% of final value)
    beta = 1 - exp(-4.6 * deltaT / ta);

end

function best_tau = find_best_overlap_lag(y, frame, ii, sr, pitch_detected, hop)
    % ==================
    % === Parameters ===
    % ==================
    % maximum drift allowed (half of the longest expected period)
    max_shift = floor((sr / pitch_detected) / 2);
    best_tau = 0;
    min_diff = inf;

    % overlap region between consecutive frames
    overlap_len = length(frame) - hop;

    % ==================
    % ==== Search ======
    % ==================
    for tau = 0 : max_shift
        % comparison length shrinks by one sample per unit of tau, since
        % the still-valid buffer content ends at the fixed boundary
        % ii + overlap_len - 1
        cmp_len = overlap_len - tau;

        % skip if shift puts us out of bounds
        if ii + tau < 1 || (ii + overlap_len - 1) > length(y) || cmp_len < 1
            continue;
        end

        % extract segments
        y_seg = y(ii + tau : ii + overlap_len - 1);
        frame_seg = frame(1 : cmp_len);

        % compute difference (AMDF-style alignment cost)
        curr_diff = sum(abs(y_seg - frame_seg));

        % save best lag
        if curr_diff < min_diff
            min_diff = curr_diff;
            best_tau = tau;
        end
    end
end