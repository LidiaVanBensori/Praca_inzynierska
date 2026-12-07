function [t, f, L_dB] = Spektrogram(nazwaPliku, t0, czasPo, fMax)

if nargin < 3 || isempty(czasPo)
    czasPo = 5.0;
end
if nargin < 4 || isempty(fMax)
    fMax = 5000;
end
czasPrzed = 0.3; 

[x, Fs] = audioread(nazwaPliku);
x = mean(x, 2);
czasNagrania = length(x) / Fs;

tStart = t0 - czasPrzed;
tKoniec = t0 + czasPo;
if tStart < 0 || tKoniec > czasNagrania
    error('Wybrany fragment wykracza poza długość nagrania.');
end
i1 = round(tStart * Fs) + 1;
i2 = round(tKoniec * Fs);
fragment = x(i1:i2);

fragment = fragment - mean(fragment);

dlugoscOkna = 0.2;  
krok = 0.02;        
N = round(dlugoscOkna * Fs);
przesuniecie = round(krok * Fs);
nakladanie = N - przesuniecie;

w = hann(N);

NFFT = 2^nextpow2(N);

[S, f, tFragment] = spectrogram( ...
    fragment, w, nakladanie, NFFT, Fs);

t = tFragment + (i1-1)/Fs - t0;

A = abs(S);

[~, nazwa, ~] = fileparts(nazwaPliku);
oznaczenie = regexp(upper(nazwa), ...
    '^(C2|A2|C4|A4|C6|A6)', 'match', 'once');
switch oznaczenie
    case 'C2'
        f0 = 65.41;
    case 'A2'
        f0 = 110.00;
    case 'C4'
        f0 = 261.63;
    case 'A4'
        f0 = 440.00;
    case 'C6'
        f0 = 1046.50;
    case 'A6'
        f0 = 1760.00;
    otherwise
        error('Nie rozpoznano dźwięku z nazwy pliku.');
end


tolerancja = max(5, 0.03*f0);
zakresF1 = (f >= f0-tolerancja) & ...
           (f <= f0+tolerancja);

zakresCzasu = (t >= 0) & (t <= min(1, czasPo));
if ~any(zakresCzasu)
    error('Brak danych w okresie odniesienia.');
end
A1 = A(zakresF1, zakresCzasu);
A1max = max(A1(:));
if A1max <= eps
    error('Amplituda pierwszej składowej jest zbyt mała.');
end


A_wzgl = A / A1max;

L_dB = 20*log10(max(A_wzgl, 1e-10));

fMax = min(fMax, Fs/2);


zakresRys = (f <= fMax);
L_rys = L_dB(zakresRys, :);
Lmax = max(L_rys(:));
gornaGranica = max(10, 5*ceil(Lmax/5));

figure;
imagesc(t, f, L_dB);
axis xy;
colormap(parula);
cb = colorbar;
cb.Label.String = 'Względna amplituda widma [dB]';
caxis([-80 gornaGranica]);
xlabel('Czas od uderzenia [s]');
ylabel('Częstotliwość [Hz]');
title(['Spektrogram: ', nazwaPliku], ...
      'Interpreter', 'none');
xlim([-czasPrzed czasPo]);
ylim([0 fMax]);

hold on;
xline(0, 'w--', 'Uderzenie', 'LineWidth', 1.2);
hold off;
end
