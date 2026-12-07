
function [f, A_dB, A1, C] = analizaFFT(nazwaPliku, f0, t0)

[x, Fs] = audioread(nazwaPliku);
x = mean(x, 2);
opoznienie = 0.1;
dlugosc = 1.0;
t_start = t0 + opoznienie;
t_koniec = t_start + dlugosc;
czasNagrania = length(x) / Fs;
if t_start < 0 || t_koniec > czasNagrania
    error('Wybrany fragment wykracza poza dlugosc nagrania.');
end
i1 = round(t_start * Fs) + 1;
liczbaProbek = round(dlugosc * Fs);
i2 = i1 + liczbaProbek - 1;
if i2 > length(x)
    error('Za malo probek do wyciecia wybranego fragmentu.');
end

fragment = x(i1:i2);
fragment = fragment - mean(fragment);
N = length(fragment);
w = hann(N);
X = fft(fragment .* w);

K = floor(N/2) + 1;
f = (0:K-1)' * Fs/N;
A = abs(X(1:K));

tolerancja = max(5, 0.03*f0);
zakres = (f >= f0-tolerancja) & ...
         (f <= f0+tolerancja);
if ~any(zakres)
    error('Nie znaleziono prazkow w otoczeniu f0.');
end
A1 = max(A(zakres));
indeksy = find(zakres);
[~, pozycja] = max(A(zakres));
f1_zmierzona = f(indeksy(pozycja));
fprintf('Czestotliwosc nominalna: %.2f Hz\n', f0);
fprintf('Czestotliwosc zmierzona: %.2f Hz\n', f1_zmierzona);
fprintf('Amplituda pierwszej skladowej: %.6f\n', A1);
if A1 <= eps
    error('Amplituda skladowej podstawowej jest zbyt mala.');
end

A_wzgl = A / A1;

A_dB = 20*log10(max(A_wzgl, eps));

fMax = 5000;
zakresC = (f >= 0) & (f <= fMax);
f_C = f(zakresC);
A_C = A(zakresC);
if sum(A_C) <= eps
    error('Amplitudy sa zbyt male do obliczenia centroidu.');
end
C = sum(f_C .* A_C) / sum(A_C);
fprintf('Centroid widmowy %s: %.2f Hz\n', nazwaPliku, C);
szerokoscPasma = 10;  % Hz
fWyk = f(zakresC);
AWyk = A_dB(zakresC);
krawedzie = 0:szerokoscPasma:fMax;
fRys = [];
ARys = [];
for k = 1:length(krawedzie)-1
    zakresPasma = ...
        (fWyk >= krawedzie(k)) & ...
        (fWyk < krawedzie(k+1));
    if ~any(zakresPasma)
        continue;
    end
    fPasmo = fWyk(zakresPasma);
    APasmo = AWyk(zakresPasma);
    [maksimum, indeksMax] = max(APasmo);
    fRys(end+1, 1) = fPasmo(indeksMax);
    ARys(end+1, 1) = maksimum;
end

figure;
plot(fRys, ARys, '-', 'color', [0.5500 0.3000 0.7500], 'LineWidth', 0.8);
grid on;
xlabel('Częstotliwość f [Hz]');
ylabel('Względny poziom amplitudy A [dB]');
title(['Widmo FFT: ', nazwaPliku]);
xlim([0 5000]);
ylim([-95 10]);
end
