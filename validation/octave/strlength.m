%> @file strlength.m
%> @brief Supply the one ASCII message operation needed by the pinned Octave study.
%> @author Watson

%> @brief Reject any use outside the covariance error preamble of PcMultiStep.
%> @param text Original ASCII diagnostic from the pinned selector.
%> @return Number of characters in the message.
function count = strlength(text)
    callers = dbstack();
    if numel(callers) < 2 || ~strcmp(callers(2).name, 'PcMultiStep') || ...
            callers(2).line ~= 745 || ~ischar(text) || ~isrow(text) || ...
            ~strcmp(text, 'Unable to calculate Pc due to invalid 3x3 covariance matrices:')
        error('conjkit:unsupportedText', 'Unexpected use of the Octave text adapter');
    end
    count = numel(text);
    fprintf('Conjkit Octave ASCII diagnostic length %d\n', count);
end
