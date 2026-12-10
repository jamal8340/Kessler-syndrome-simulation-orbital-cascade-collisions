from kessler_sim.launcher import choose
from kessler_sim.cascade import DEFAULT_ACTIVE_PAIR_AVOIDANCE


def pick(*answers):
    it = iter(answers)
    return choose(lambda _: next(it))


def test_default_menu_and_control():
    mode, args = pick(*(['']*7))
    assert mode == 'cascade' and '--replay' in args and '--pause-at-events' in args
    assert float(args[args.index('--active-pair-avoidance')+1]) == DEFAULT_ACTIVE_PAIR_AVOIDANCE == .9
    mode, args = pick('3', '', '', '', '', '')
    assert args[args.index('--active-pair-avoidance')+1] == '0.0'


def test_impact_and_drag():
    mode, args = pick('2', *(['']*10))
    assert '--initial-impact' in args and '--impact-altitude-km' in args
    assert pick('5', '2', '1') == ('drag_preview', ['--rate','2.0','--years','1.0','--scenario','reference'])
    assert pick('0') is None


def test_invalid_input_reprompt():
    assert pick('bad', '9', '0') is None
