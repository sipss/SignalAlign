function data = loadMatrixCsv(input_file)
%LOADMATRIXCSV Load a matrix-like signal dataset from a CSV file.
%
% data = signalalign.loadMatrixCsv(input_file) reads a CSV file containing
% one common signal axis and multiple signals arranged in matrix form.
%
% Expected CSV format:
%   Row 1, columns 2:end      Time/index axis values
%   Rows 2:end, column 1      Sample labels or sample identifiers
%   Rows 2:end, columns 2:end Signal matrix
%
% The first column of the data rows is currently used only to identify where
% the signal matrix starts. Sample labels are not imported as names; numeric
% signal IDs are generated from the row order.
%
% Input:
%   input_file - Path to the CSV file.
%
% Output:
%   data       - Structure containing:
%                  signals     nSignals-by-nPoints numeric signal matrix
%                  axis        1-by-nPoints signal axis
%                  signal_ids  nSignals-by-1 numeric signal identifiers
%
% Notes:
%   This function does not preprocess, normalize, align or transform the
%   signals. It only loads the CSV file and organizes the data in the
%   structure expected by the SignalAlign pipeline.
%
% See also:
%   signalalign.runTwoStageAlignment,
%   signalalign.detectPeaksAll,
%   signalalign.runAffinePrewarpStage

T = readtable(input_file);

signals = table2array(T(2:end, 2:end));
axis_values = table2array(T(1, 2:end));

data = struct();
data.signals = signals;
data.axis = axis_values(:)';
data.signal_ids = (1:size(signals, 1))';

end