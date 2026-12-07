function rysujOdchylenia( ...
    wyniki, odchylenia, dzwieki, metoda, dzwiekDuzy)

if nargin < 4 || isempty(metoda)
    metoda = 'standard';
end
N = numel(dzwieki);
if numel(wyniki) ~= N || numel(odchylenia) ~= N
    error('Niezgodna liczba zestawow danych.');
end

maksOdch = zeros(1, N);
maxN = 0;
for k = 1:N
    n = wyniki{k}.n(:);
    blad = odchylenia{k}(:);
    if numel(n) ~= numel(blad)
        error('Niezgodna liczba punktow dla %s.', dzwieki{k});
    end
    poprawne = isfinite(n) & isfinite(blad);
    if ~any(poprawne)
        error('Brak poprawnych odchylen dla %s.', dzwieki{k});
    end
    maksOdch(k) = max(abs(blad(poprawne)));
    maxN = max(maxN, max(n(poprawne)));
end

if nargin < 5 || isempty(dzwiekDuzy)
    [~, indeksDuzy] = max(maksOdch);
else
    indeksDuzy = find(strcmpi(dzwieki, dzwiekDuzy), 1);
    if isempty(indeksDuzy)
        error('Wybranego dzwieku nie ma w zestawie.');
    end
end
if strcmpi(metoda, 'dwieOsie') && N < 2
    error('Do wykresu z dwiema osiami potrzeba dwoch dzwiekow.');
end


kolory = [
    0.0000 0.4470 0.7410   % Niebieski
    0.8500 0.2000 0.5000   % Rozowy
    0.1000 0.5000 0.3000   % Zielony
    ];
znaczniki = {'o', 'd', 's'};
figure;
hold on;
h = gobjects(1, N);
etykiety = dzwieki;

for k = 1:N
    n = wyniki{k}.n(:);
    blad = odchylenia{k}(:);
    poprawne = isfinite(n) & isfinite(blad);

    oktawa = str2double(dzwieki{k}(end));
    indeksKoloru = find([2 4 6] == oktawa, 1);
    if isempty(indeksKoloru)
        indeksKoloru = mod(k-1, 3) + 1;
    end
    kolor = kolory(indeksKoloru,:);
    znacznik = znaczniki{indeksKoloru};

    if strcmpi(metoda, 'dwieOsie')
        if k == indeksDuzy
            yyaxis right;
        else
            yyaxis left;
        end
    end

    if strcmpi(metoda, 'skala10') && k == indeksDuzy
        blad = blad * 0.1;
        etykiety{k} = ...
            [dzwieki{k}, ' (\times 10^{-1})'];
    end
    
    h(k) = plot(n(poprawne), blad(poprawne), ...
        'LineStyle', 'none', ...
        'Marker', znacznik, ...
        'Color', kolor, ...
        'MarkerFaceColor', kolor, ...
        'MarkerSize', 7);
end

if strcmpi(metoda, 'dwieOsie')

    yyaxis left;
    pozostale = setdiff(1:N, indeksDuzy);
    zakresL = 1.15 * max(maksOdch(pozostale));
    zakresL = max(zakresL, 1e-6);
    ylim([-zakresL zakresL]);
    ylabel('Odchylenie [Hz]');

    yline(0, 'k--', 'LineWidth', 1);

    yyaxis right;
    zakresP = 1.15 * maksOdch(indeksDuzy);
    zakresP = max(zakresP, 1e-6);
    ylim([-zakresP zakresP]);
    ylabel(sprintf( ...
        'Odchylenie %s [Hz]', ...
        dzwieki{indeksDuzy}));

    ax = gca;
    ax.YAxis(1).Color = [0.2 0.2 0.2];
    ax.YAxis(2).Color = [0.2 0.2 0.2];
elseif strcmpi(metoda, 'skala10')

    ylabel('Odchylenie przedstawione na wykresie [Hz]');
    yline(0, 'k--', 'LineWidth', 1);
elseif strcmpi(metoda, 'standard')
    ylabel('Odchylenie od modelu [Hz]');
    yline(0, 'k--', 'LineWidth', 1);
else
    error('Nieznana metoda rysowania wykresu.');
end

grid on;
xlabel('Numer składowej n');
title(sprintf( ...
    'Odchylenia od modelu inharmoniczności - %s', ...
    strjoin(dzwieki, ', ')));
legend(h, etykiety, 'Location', 'best');
xticks(1:maxN);
xlim([0.5 maxN+0.5]);
hold off;
end
