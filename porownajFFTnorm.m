
function [C1, C2] = porownajFFTnorm(plik1, plik2, f0, t01, t02)

[f1, A_dB1, C1, fPodst1] = obliczWidmo(plik1, f0, t01);
[f2, A_dB2, C2, fPodst2] = obliczWidmo(plik2, f0, t02);

fMax = min([5000, max(f1), max(f2)]);

[fRys1, ARys1] = przygotujWykres(f1, A_dB1, fMax);
[fRys2, ARys2] = przygotujWykres(f2, A_dB2, fMax);

rozowy = [0.85 0.20 0.50];
niebieski = [0.20 0.45 0.85];

alpha = 0.35;

niebieski_jasny = alpha*niebieski + (1-alpha)*[1 1 1];
figure('Color', 'w');
plot(fRys1, ARys1, ...
    'Color', rozowy, ...
    'LineWidth', 0.8);
hold on;
plot(fRys2, ARys2, ...
    'Color', niebieski_jasny, ...
    'LineWidth', 0.8);
hold off;
grid on;
xlabel('Częstotliwość f [Hz]');
ylabel('Względny poziom amplitudy A [dB]');
title('Porównanie znormalizowanych widm FFT');
legend('Pierwszy egzemplarz', ...
    'Drugi egzemplarz', ...
    'Location', 'northeast');
xlim([0 fMax]);
ylim([-95 10]);

fprintf('\nPIERWSZY EGZEMPLARZ\n');
fprintf('Nagranie: %s\n', plik1);
fprintf('Czestotliwosc podstawowa: %.2f Hz\n', fPodst1);
fprintf('Centroid widmowy: %.2f Hz\n', C1);
fprintf('\nDRUGI EGZEMPLARZ\n');
fprintf('Nagranie: %s\n', plik2);
fprintf('Czestotliwosc podstawowa: %.2f Hz\n', fPodst2);
fprintf('Centroid widmowy: %.2f Hz\n', C2);
fprintf('\nRoznica centroidow: %.2f Hz\n', abs(C1-C2));
end

function [f, A_dB, C, fPodst] = obliczWidmo(plik, f0, t0)

[x, Fs] = audioread(plik);
x = mean(x, 2);

opoznienie = 0.1;
dlugosc = 1.0;
fMax = min(5000, Fs/2);

i1 = round((t0 + opoznienie)*Fs) + 1;
N = round(dlugosc*Fs);
i2 = i1 + N - 1;
if i1 < 1 || i2 > length(x)
    error('Wybrany fragment wykracza poza nagranie.');
end
fragment = x(i1:i2);

fragment = fragment - mean(fragment);

w = hann(N);
X = fft(fragment .* w);

K = floor(N/2) + 1;
f = (0:K-1)' * Fs/N;
A = abs(X(1:K));

tolerancja = max(5, 0.03*f0);
indeksy = find(abs(f-f0) <= tolerancja);
if isempty(indeksy)
    error('Nie znaleziono pierwszej skladowej.');
end
[~, indeksMax] = max(A(indeksy));
fPodst = f(indeksy(indeksMax));

zakres = (f >= 0) & (f <= fMax);
Amax = max(A(zakres));
if Amax <= eps
    error('Amplituda sygnalu jest zbyt mala.');
end
A_dB = 20*log10(max(A/Amax, eps));

f_C = f(zakres);
A_C = A(zakres);
C = sum(f_C .* A_C) / sum(A_C);
end



function [fRys, ARys] = przygotujWykres(f, A_dB, fMax)
szerokoscPasma = 10;
krawedzie = 0:szerokoscPasma:fMax;
if krawedzie(end) < fMax
    krawedzie(end+1) = fMax;
end
fRys = [];
ARys = [];
for k = 1:length(krawedzie)-1
    if k == length(krawedzie)-1
        zakres = (f >= krawedzie(k)) & ...
                 (f <= krawedzie(k+1));
    else
        zakres = (f >= krawedzie(k)) & ...
                 (f < krawedzie(k+1));
    end
    indeksy = find(zakres);
    if isempty(indeksy)
        continue;
    end
    [wartoscMax, indeks] = max(A_dB(indeksy));
    fRys(end+1,1) = f(indeksy(indeks));
    ARys(end+1,1) = wartoscMax;
end
end
