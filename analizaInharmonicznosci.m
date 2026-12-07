function [wyniki, B, f1, odchylenia] = analizaInharmonicznosci( ...
    f, A_dB, f0, ile, dzwiek, fMax)

if nargin < 5 || isempty(dzwiek)
    dzwiek = '';
end
if nargin < 6 || isempty(fMax)
    fMax = 5000;
end
f = f(:);
A_dB = A_dB(:);
fMax = min(fMax, f(end));

A = 10.^(A_dB/20);

ile = min(ile, floor(fMax/f0));
if ile < 2
    error('Zakres czestotliwosci obejmuje mniej niz 2 skladowe.');
end
n = (1:ile)';

fTeor = n * f0;

fPom = NaN(ile, 1);

for k = 1:ile
    tolerancja = max(5, 0.03*fTeor(k));
    indeksy = find( ...
        f >= fTeor(k)-tolerancja & ...
        f <= fTeor(k)+tolerancja);
    if numel(indeksy) < 3
        continue;
    end

    [~, poz] = max(A(indeksy));
    idx = indeksy(poz);
    
    if poz == 1 || poz == numel(indeksy)
        continue;
    end

    kontrast = A_dB(idx) - median(A_dB(indeksy));
    if kontrast < 10
        continue;
    end

    if idx <= 1 || idx >= numel(A)
        continue;
    end
    y = log(max(A(idx-1:idx+1), realmin));
    mianownik = y(1) - 2*y(2) + y(3);
    delta = 0;
    if mianownik < 0
        d = 0.5 * (y(1)-y(3)) / mianownik;
        if abs(d) <= 1
            delta = d;
        end
    end
    df = f(2)-f(1);
    
    fPom(k) = f(idx) + delta*df;
end

f1 = fPom(1);

poprawne = isfinite(fPom);
B = NaN;
ft = NaN;
Bn = NaN(ile, 1);

odchylenia = NaN(ile, 1);
if sum(poprawne) >= 2
    nFit = n(poprawne);
    fFit = fPom(poprawne);
    xFit = nFit.^2;
    yFit = (fFit./nFit).^2;
    p = polyfit(xFit, yFit, 1);
    a = p(1);
    b = p(2);
    if b > 0
        ft = sqrt(b);
        B = a/b;
        Bn(poprawne) = ...
            ((fPom(poprawne)./(nFit*ft)).^2 - 1) ...
            ./ nFit.^2;
    end
    if sum(poprawne) < 3
        warning(['Wspolczynnik B wyznaczono tylko ' ...
                 'z dwoch skladowych. Wynik jest niepewny.']);
    end
    if isfinite(B) && B < 0
        warning(['Otrzymano ujemne B. Sprawdz ' ...
                 'identyfikacje skladowych i dokladnosc FFT.']);
    end
else
    warning('Za malo skladowych do obliczenia B.');
end

roznica = fPom - fTeor;
wyniki = table(n, fTeor, fPom, roznica, Bn, ...
    'VariableNames', ...
    {'n', 'f_teor_Hz', 'f_pom_Hz', 'roznica_Hz', 'B_n'});
fprintf('\nAnaliza inharmonicznosci - %s\n', dzwiek);
disp(wyniki);

fprintf('Czestotliwosc nominalna f0: %.2f Hz\n', f0);
fprintf('Czestotliwosc pierwszej skladowej f1: %.3f Hz\n', f1);
fprintf('Wspolczynnik inharmonicznosci B: %.6g\n', B);
fprintf('Liczba wykrytych skladowych: %d\n', sum(poprawne));

if isfinite(B) && isfinite(ft) && B >= 0 && ft > 0
    fModel = n .* ft .* sqrt(1 + B*n.^2);
    odchylenia = fPom - fModel;

    figure;
    plot(n, fTeor, 'k--', 'LineWidth', 1.2);
    hold on;
    plot(n, fModel, 'b-', 'LineWidth', 1.5);
    plot(n(poprawne), fPom(poprawne), 'ro', ...
        'MarkerSize', 7, ...
        'MarkerFaceColor', 'r');
    grid on;
    xlabel('Numer składowej n');
    ylabel('Częstotliwość [Hz]');
    title(sprintf( ...
        'Porównanie częstotliwości składowych - %s', dzwiek));
    legend('Częstotliwości teoretyczne (nf_0)', ...
           'Częstotliwości z dopasowanego modelu', ...
           'Częstotliwości zmierzone (FFT)', ...
           'Location', 'northwest');
    text(0.97, 0.05, sprintf('B = %.3e', B), ...
        'Units', 'normalized', ...
        'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'bottom', ...
        'FontSize', 11, ...
        'FontWeight', 'bold', ...
        'BackgroundColor', 'white', ...
        'EdgeColor', [0.5 0.5 0.5], ...
        'Margin', 7);
    xticks(n);
    xlim([0.5 max(n)+0.5]);
    hold off;

    figure;
    plot(n(poprawne), odchylenia(poprawne), 'bo', ...
        'MarkerSize', 7, ...
        'MarkerFaceColor', 'b');
    hold on;

    yline(0, 'k--', 'LineWidth', 1.2);
    grid on;
    xlabel('Numer składowej n');
    ylabel('Odchylenie od modelu [Hz]');
    title(sprintf( ...
        'Odchylenia od modelu inharmoniczności - %s', ...
        dzwiek));
    xticks(n);
    xlim([0.5 max(n)+0.5]);
    hold off;
else
    warning(['Nie narysowano wykresow: ' ...
             'brak poprawnego dopasowania modelu.']);
end
end
