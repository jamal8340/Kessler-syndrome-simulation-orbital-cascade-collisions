"""Interactive terminal launcher for the Unity-compatible backends."""
from __future__ import annotations

import math
from .cascade import DEFAULT_ACTIVE_PAIR_AVOIDANCE
from .scenario import available_scenarios


def ask(label, default, convert, valid, read=input):
    while True:
        raw = read(f'{label} [{default}]: ').strip()
        try:
            value = convert(raw or str(default))
            if valid(value):
                return value
        except (ValueError, OverflowError):
            pass
        print('Niepoprawna wartosc. Sprobuj ponownie.')


def choose(read=input):
    print('\n=== KESSLER: wybierz tryb ===\n'
          '1. Kaskada katalogu (unikanie kolizji aktywnych par)\n'
          '2. Kaskada z duza kolizja poczatkowa\n'
          '3. Kaskada kontrolna (bez unikania)\n'
          '4. Opór atmosferyczny: katalog\n'
          '5. Opór atmosferyczny: 400 i 800 km\n'
          '6. Zwykly serwer / scenariusze historyczne\n'
          '0. Wyjscie')
    mode = ask('Tryb', 1, int, lambda x: 0 <= x <= 6, read)
    if mode == 0:
        return None
    positive = lambda x: math.isfinite(x) and x > 0
    rate = ask('Klatki backendu/s (2 = lekki, 5 = normalny)', 5, float,
               lambda x: positive(x) and x <= 30, read)
    args = ['--rate', str(rate)]
    if mode == 6:
        names = available_scenarios()
        print('\n'.join(f'{i+1}. {name}' for i, name in enumerate(names)))
        idx = ask('Scenariusz', 1, int, lambda x: 1 <= x <= len(names), read)
        return 'server', args + ['--scenario', names[idx-1]]
    years = ask('Lata symulacji', .1 if mode <= 3 else 1, float,
                lambda x: positive(x) and x <= 50, read)
    args += ['--years', str(years)]
    if mode >= 4:
        return 'drag_preview', args + ['--scenario', 'reference' if mode == 5 else 'catalogue']
    seed = ask('Seed', 1, int, lambda x: x >= 0, read)
    step = ask('Krok statystyczny w godzinach', 24, float, positive, read)
    cube = ask('Bok kostki [km]', 10, float, positive, read)
    avoid = 0. if mode == 3 else ask('Redukcja ryzyka aktywnych par (0..1, eksperymentalna)',
                                    DEFAULT_ACTIVE_PAIR_AVOIDANCE, float, lambda x: 0 <= x <= 1, read)
    args += ['--seed', str(seed), '--step-s', str(step*3600), '--cube-km', str(cube),
             '--active-pair-avoidance', str(avoid), '--replay', '--pause-at-events',
             '--max-objects', '40000', '--max-catalogue', '70000']
    if mode == 2:
        args += ['--initial-impact']
        for flag, label, default in [('--impact-altitude-km', 'Wysokosc [km]', 800),
                                     ('--impact-mass-a-kg', 'Masa A [kg]', 9000),
                                     ('--impact-mass-b-kg', 'Masa B [kg]', 1000),
                                     ('--impact-speed-kms', 'Predkosc wzgledna [km/s]', 10)]:
            args += [flag, str(ask(label, default, float, positive, read))]
    return 'cascade', args


def main():
    from . import cascade, drag_preview, server
    backends = {'cascade': cascade.main, 'drag_preview': drag_preview.main, 'server': server.main}
    while True:
        try:
            selected = choose()
        except (KeyboardInterrupt, EOFError):
            print('\nKoniec.')
            return 0
        if selected is None:
            return 0
        mode, args = selected
        print(f'\nUruchamiam {mode} {" ".join(args)}\nUnity: Play; Ctrl+C wraca do menu.\n', flush=True)
        try:
            backends[mode](args)
        except KeyboardInterrupt:
            pass
        except SystemExit as exc:
            print(f'Backend zakonczyl sie kodem {exc.code}.')
        except OSError as exc:
            print(f'Nie mozna uruchomic backendu: {exc}')


if __name__ == '__main__':
    raise SystemExit(main())
