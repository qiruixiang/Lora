%% LoRa BER Simulation with LDPC Coding
% This script evaluates the BER of a LoRa link before and after LDPC
% decoding over an additive white Gaussian noise (AWGN) channel.
%
% Requirements:
%   - MATLAB R2021b or later
%   - Communications Toolbox
%   - Custom functions NR_H.m and genChirp.m on the MATLAB path

clear;
clc;
close all;

%% LoRa signal parameters
spreadingFactor  = 8;
symbolLength     = 2^spreadingFactor;
bandwidth        = 125e3;
oversamplingRate = 1;
sampleRate       = oversamplingRate * bandwidth; 

%% LDPC code configuration
% NR_H returns the base matrix and lifting size for the requested LDPC code.
targetInformationLength = 1000;
targetCodewordLength     = 1800;
ldpcParameters = NR_H( ...
    targetInformationLength, targetCodewordLength);

baseMatrix   = ldpcParameters.H_base;
liftingSize  = ldpcParameters.Z;
parityCheckMatrix = ldpcQuasiCyclicMatrix(liftingSize, baseMatrix);

ldpcEncoderCfg = ldpcEncoderConfig(parityCheckMatrix);
ldpcDecoderCfg = ldpcDecoderConfig(parityCheckMatrix);

% Use the configuration object as the authoritative source of code
% dimensions. This prevents rounding errors from K/R calculations.
numInformationBits = ldpcEncoderCfg.NumInformationBits;
numCodedBits        = ldpcEncoderCfg.BlockLength;
codeRate            = ldpcEncoderCfg.CodeRate;

numTransmitSymbols = numCodedBits / spreadingFactor;
maxDecoderIterations = 15;

%% Simulation parameters
ebNoDb                 = 3:0.5:3;  % Example: use 0:0.5:5 for a BER curve
numMonteCarloRuns      = 30000;
fractionalTimingOffset = 0;

% Convert Eb/N0 to the sample-level SNR used by the waveform simulation.
% The conversion accounts for the LoRa spreading gain and the LDPC rate.
snrDb = ebNoDb ...
    - 10*log10(symbolLength / (spreadingFactor * codeRate));

assert(fractionalTimingOffset >= 0 && fractionalTimingOffset <= 1, ...
    'fractionalTimingOffset must lie in the interval [0, 1].');

timingOffsetSamples = fractionalTimingOffset * oversamplingRate;
assert(abs(timingOffsetSamples - round(timingOffsetSamples)) < 1e-12, ...
    ['fractionalTimingOffset * oversamplingRate must be an integer so ' ...
     'that the timing offset lies on the oversampled sampling grid.']);
timingOffsetSamples = round(timingOffsetSamples);

%% Receiver initialization
% Generate the local downchirp used to dechirp the received upchirp.
[localDownchirp, ~] = genChirp( ...
    symbolLength, 1, symbolLength, 0, 1, 1, 0);
localDownchirp = reshape(localDownchirp, 1, []);

assert(numel(localDownchirp) == symbolLength, ...
    'genChirp returned a local downchirp with an unexpected length.');

% Precompute the bit labels of all FFT bins. The left-most column is the
% most significant bit, matching the transmitter symbol mapping.
fftBinBitLabels = de2bi((0:symbolLength-1).', ...
    spreadingFactor, 'left-msb');

numSnrPoints = numel(snrDb);
preDecoderBitErrors  = zeros(numSnrPoints, numMonteCarloRuns);
postDecoderBitErrors = zeros(numSnrPoints, numMonteCarloRuns);

%% Monte Carlo simulation
for snrIndex = 1:numSnrPoints
    parfor runIndex = 1:numMonteCarloRuns
        %% Transmitter: source generation and LDPC encoding
        informationBits = randi([0 1], numInformationBits, 1);
        codedBits = ldpcEncode(informationBits, ldpcEncoderCfg);

        % Map every group of SF coded bits to one LoRa symbol. Using
        % 'left-msb' explicitly avoids ambiguity in the bit order.
        codedBitMatrix = reshape( ...
            codedBits, spreadingFactor, numTransmitSymbols).';
        transmitSymbols = bi2de(codedBitMatrix, 'left-msb');

        %% Transmitter: LoRa chirp modulation
        numWaveformSamples = ...
            numTransmitSymbols * symbolLength * oversamplingRate;

        % Retain one additional oversampling interval as a guard region for
        % the timing-offset operation at the receiver.
        transmitSignal = zeros( ...
            1, numWaveformSamples + oversamplingRate);
        phase = 0;

        for symbolIndex = 1:numTransmitSymbols
            [chirp, phase] = genChirp( ...
                symbolLength, oversamplingRate, ...
                oversamplingRate * symbolLength, ...
                transmitSymbols(symbolIndex), 0, 1, phase);
            chirp = reshape(chirp, 1, []);

            assert(numel(chirp) == oversamplingRate * symbolLength, ...
                'genChirp returned a modulated chirp with an unexpected length.');

            firstSample = 1 + oversamplingRate * symbolLength ...
                * (symbolIndex - 1);
            lastSample = oversamplingRate * symbolLength * symbolIndex;
            transmitSignal(firstSample:lastSample) = chirp;
        end

        %% AWGN channel
        signalAmplitude = 10^(snrDb(snrIndex) / 20);
        noise = sqrt(1/2) * ( ...
            randn(1, numel(transmitSignal)) ...
            + 1j*randn(1, numel(transmitSignal)));
        receiveSignal = signalAmplitude * transmitSignal + noise;

        % Select one sample per chip after applying the timing offset.
        numBasebandSamples = numTransmitSymbols * symbolLength;
        firstDownsample = timingOffsetSamples + oversamplingRate;
        downsampleIndices = firstDownsample:oversamplingRate: ...
            firstDownsample + (numBasebandSamples - 1) * oversamplingRate;
        receiveSignalDownsampled = receiveSignal(downsampleIndices);

        %% Receiver: dechirping, FFT demodulation, and LLR calculation
        bitLlrs = zeros(numCodedBits, 1);

        for symbolIndex = 1:numTransmitSymbols
            firstSample = 1 + symbolLength * (symbolIndex - 1);
            lastSample = symbolLength * symbolIndex;
            receiveSamples = ...
                receiveSignalDownsampled(firstSample:lastSample);

            fftMagnitude = abs( ...
                fft(receiveSamples .* localDownchirp)).';
            symbolLlrs = zeros(spreadingFactor, 1);

            % Max-log approximation: for each bit position, compare the
            % largest FFT magnitude among the bins labelled 0 and 1.
            for bitIndex = 1:spreadingFactor
                maxMetricForZero = max( ...
                    fftMagnitude(fftBinBitLabels(:, bitIndex) == 0));
                maxMetricForOne = max( ...
                    fftMagnitude(fftBinBitLabels(:, bitIndex) == 1));

                % A positive LLR indicates that bit 0 is more likely, as
                % required by ldpcDecode.
                symbolLlrs(bitIndex) = 2 * signalAmplitude * ...
                    (maxMetricForZero - maxMetricForOne);
            end

            firstBit = 1 + spreadingFactor * (symbolIndex - 1);
            lastBit = spreadingFactor * symbolIndex;
            bitLlrs(firstBit:lastBit) = symbolLlrs;
        end

        %% Hard detection and LDPC decoding
        % ldpcEncode produces a systematic codeword, so the first K coded
        % bits correspond to the original information bits.
        hardDetectedInformationBits = ...
            bitLlrs(1:numInformationBits) < 0;

        decodedInformationBits = ldpcDecode( ...
            bitLlrs, ldpcDecoderCfg, maxDecoderIterations);
        decodedInformationBits = logical(decodedInformationBits);

        %% Error counting
        preDecoderBitErrors(snrIndex, runIndex) = nnz( ...
            hardDetectedInformationBits ~= informationBits);
        postDecoderBitErrors(snrIndex, runIndex) = nnz( ...
            decodedInformationBits ~= informationBits);
    end
end

%% BER calculation and result display
berBeforeLdpcDecoding = sum(preDecoderBitErrors, 2) ...
    / (numInformationBits * numMonteCarloRuns);
berAfterLdpcDecoding = sum(postDecoderBitErrors, 2) ...
    / (numInformationBits * numMonteCarloRuns);

results = table(ebNoDb(:), snrDb(:), ...
    berBeforeLdpcDecoding, berAfterLdpcDecoding, ...
    'VariableNames', {'EbNo_dB', 'SNR_dB', ...
    'BER_Before_LDPC_Decoding', 'BER_After_LDPC_Decoding'});

disp(results);