function f = closest_note_detector(pitch, scale_name, A)
    % Returns the frequency of the closest note in scale_name to pitch.
    % A: reference frequency for A4 (typically 440 Hz)

    note_dict = build_note_dict();
    selected_scale = note_dict(scale_name);

    C0 = get_note_freq("C", 0, note_dict, A);
    scale = selected_scale{1};
    num_notes = numel(scale);

    % base octave (floor rounding)
    octave = floor(log2(pitch / C0));

    % preallocate for one octave
    note_frequencies = zeros(1, num_notes);
    for ii = 1 : num_notes
        note_frequencies(ii) = get_note_freq(scale(ii), octave, note_dict, A);
    end

    [~, idx] = min(abs(note_frequencies - pitch));
    f = note_frequencies(idx);
end

% =========================================================================

function f = get_note_freq(note, octave, note_dict, A)
    notes = note_dict("chromatic");
    notes = notes{1};
    index = find(notes == note);
    f = A * 2^((index - 10) / 12) * 2^(octave - 4);
end

function note_dict = build_note_dict()
    note_dict = dictionary( ...
        "chromatic", ...
        {["C","C#","D","D#","E","F","F#","G","G#","A","A#","B"]} ...
    );

    % major scales
    note_dict("C major")  = {["C","D","E","F","G","A","B"]};
    note_dict("C# major") = {["C#","D#","F","F#","G#","A#","C"]};
    note_dict("D major")  = {["D","E","F#","G","A","B","C#"]};
    note_dict("D# major") = {["D#","F","G","G#","A#","C","D"]};
    note_dict("E major")  = {["E","F#","G#","A","B","C#","D#"]};
    note_dict("F major")  = {["F","G","A","A#","C","D","E"]};
    note_dict("F# major") = {["F#","G#","A#","B","C#","D#","F"]};
    note_dict("G major")  = {["G","A","B","C","D","E","F#"]};
    note_dict("G# major") = {["G#","A#","C","C#","D#","F","G"]};
    note_dict("A major")  = {["A","B","C#","D","E","F#","G#"]};
    note_dict("A# major") = {["A#","C","D","D#","F","G","A"]};
    note_dict("B major")  = {["B","C#","D#","E","F#","G#","A#"]};

    % minor scales
    note_dict("C minor")  = {["C","D","D#","F","G","G#","A#"]};
    note_dict("C# minor") = {["C#","D#","E","F#","G#","A","B"]};
    note_dict("D minor")  = {["D","E","F","G","A","A#","C"]};
    note_dict("D# minor") = {["D#","F","F#","G#","A#","B","C#"]};
    note_dict("E minor")  = {["E","F#","G","A","B","C","D"]};
    note_dict("F minor")  = {["F","G","G#","A#","C","C#","D#"]};
    note_dict("F# minor") = {["F#","G#","A","B","C#","D","E"]};
    note_dict("G minor")  = {["G","A","A#","C","D","D#","F"]};
    note_dict("G# minor") = {["G#","A#","B","C#","D#","E","F#"]};
    note_dict("A minor")  = {["A","B","C","D","E","F","G"]};
    note_dict("A# minor") = {["A#","C","C#","D#","F","F#","G#"]};
    note_dict("B minor")  = {["B","C#","D","E","F#","G","A"]};
end
