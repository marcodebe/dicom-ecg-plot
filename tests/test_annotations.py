"""Tests for header measurements and the interpretation block."""
import os
import subprocess
import sys
from types import SimpleNamespace

import pytest

from ecg import ECG
from ecg.constants import (
    INTERPRETATION_MAX_LINES, INTERPRETATION_WRAP_WIDTH, NO_DIAGNOSTIC_USE_TEXT,
)
from ecg.plotter import ECGPlotter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SAMPLE = os.path.join(ROOT, 'sample_files', 'anonymous_ecg.dcm')


class Item(SimpleNamespace):
    def get(self, key, default=None):
        return getattr(self, key, default)


def measurement(name, value, code=None, meaning=None):
    item = Item(ConceptNameCodeSequence=[Item(CodeMeaning=name)], NumericValue=value)
    if code or meaning:
        item.MeasurementUnitsCodeSequence = [Item(CodeValue=code, CodeMeaning=meaning)]
    return item


def plotter(*annotations):
    p = ECGPlotter.__new__(ECGPlotter)
    p.reader = Item(dicom=Item(WaveformAnnotationSequence=list(annotations)))
    return p


def header(*annotations):
    rate, rr = plotter(*annotations)._legend().split('\n')[:2]
    return rate.split(': ')[1], rr.split(': ')[1]


@pytest.mark.parametrize('value, code, meaning, expected', [
    ('800', 'ms', 'milliseconds', ('75 BPM', '800 ms')),
    ('0.8', 's', 'seconds', ('75 BPM', '0.8 s')),
    ('800', 'MSEC', None, ('75 BPM', '800 ms')),
    # code from another scheme: fall back to its meaning
    ('800', '258674000', 'milliseconds', ('75 BPM', '800 ms')),
    ('800', None, None, ('(unknown) BPM', '(unknown)')),
    ('0.013', 'min', 'minutes', ('(unknown) BPM', '(unknown)')),
    (None, 'ms', None, ('(unknown) BPM', '(unknown)')),
    ('0', 'ms', None, ('(unknown) BPM', '(unknown)')),
    ('-800', 'ms', None, ('(unknown) BPM', '(unknown)')),
])
def test_rr_and_derived_rate(value, code, meaning, expected):
    assert header(measurement('RR Interval', value, code, meaning)) == expected


@pytest.mark.parametrize('rr, rate', [('982', '61 BPM'), ('1153', '52 BPM'), ('810', '74 BPM')])
def test_calculated_rate_is_a_whole_number(rr, rate):
    assert header(measurement('RR Interval', rr, 'ms'))[0] == rate


def test_no_rr():
    assert header(measurement('PR Interval', '160', 'ms')) == ('(unknown) BPM', '(unknown)')


def coded(name, value, code=None, unit=None):
    item = measurement(name, value, unit)
    item.ConceptNameCodeSequence[0].CodeValue = code
    return item


axis = coded


@pytest.mark.parametrize('name', ['VRate', 'Ventricular Heart Rate', 'Heart Rate'])
def test_device_rate_wins(name):
    assert header(measurement('RR Interval', '800', 'ms'),
                  measurement(name, '72')) == ('72 BPM', '800 ms')


@pytest.mark.parametrize('unit', ['/min', '{H.B.}/min', '{beats}/min', 'bpm', 'BPM'])
def test_rr_calculated_from_rate(unit):
    assert header(measurement('VRate', '52', unit)) == ('52 BPM', '1154 ms')
    # an RR without a unit cannot be shown, so it is calculated too
    assert header(measurement('VRate', '52', unit),
                  measurement('RR Interval', '1153')) == ('52 BPM', '1154 ms')


@pytest.mark.parametrize('unit', [None, 'Hz'])
def test_rr_not_calculated_without_rate_unit(unit):
    assert header(measurement('VRate', '52', unit)) == ('52 BPM', '(unknown)')


def test_zero_rate_is_not_a_measurement():
    assert header(measurement('Ventricular Heart Rate', '0', '/min'),
                  measurement('RR Interval', '800', 'ms')) == ('75 BPM', '800 ms')


def test_atrial_rate_is_not_used():
    assert header(coded('Atrial Heart Rate', '300', '5.10.2.5-3', '/min')) == ('(unknown) BPM', '(unknown)')


def test_ge_mac5():
    """Measurements as stored by a GE MAC 5 A4."""
    lines = plotter(
        coded('Ventricular Heart Rate', '52', '5.10.2.5-1', '/min'),
        coded('Atrial Heart Rate', '53', '5.10.2.5-3', '/min'),
        coded('PR Interval', '144', '5.13.5-7', 'ms'),
        coded('QRS Duration', '106', '5.13.5-9', 'ms'),
        coded('QT Interval', '416', '5.13.5-11', 'ms'),
        coded('RR Interval', '1153', '5.10.2.1-3', 'ms'),
        coded('QTc Interval', '386', '5.10.2.5-5', 'ms'),
        coded('QTc Bazett', '387', '2:15880', 'ms'),
        coded('P Axis', '3', '5.10.3-11', 'deg'),
        coded('R Axis', '74', '5.10.3-13', 'deg'),
        coded('T Axis', '46', '5.10.3-15', 'deg'),
    )._legend().split('\n')
    assert [line.split(': ')[1] for line in lines] == [
        '52 BPM', '1153 ms', '144 ms', '106 ms', '416/386 ms', '3 - 74 - 46']


def test_rate_label():
    code = 'from ecg import i18n; print(i18n.ventr_freq)'
    for lang, label in (('en_US', 'Heart Rate'), ('it_IT', 'Freq. Ventr.')):
        env = dict(os.environ, LANGUAGE=lang, LC_ALL=lang + '.UTF-8')
        out = subprocess.run([sys.executable, '-W', 'ignore', '-c', code],
                             env=env, cwd=ROOT, capture_output=True, text=True, check=True)
        assert out.stdout.strip() == label


P, T = axis('P Axis', '74'), axis('T Axis', '57')


@pytest.mark.parametrize('annotations, expected', [
    ([P, axis('QRS Axis', '52'), T], '74 - 52 - 57'),
    ([P, axis('R Axis', '52'), T], '74 - 52 - 57'),
    ([P, axis('QRS axis', '52'), axis('T axis', '57')], '74 - 52 - 57'),
    ([P, axis('Frontal axis', '52', '2:16132'), T], '74 - 52 - 57'),
    ([P, axis('QRS Axis', '-30'), T], '74 - -30 - 57'),
    ([P, axis('QRS Axis', '0'), T], '74 - 0 - 57'),
    ([P, T], '74 - ? - 57'),
    ([axis('QRS Axis', '52'), T], '? - 52 - 57'),
    ([P, axis('QRS Axis', None), T], '74 - ? - 57'),
    # an empty duplicate does not hide the value; QRS Axis beats R Axis
    ([P, axis('QRS Axis', '52'), axis('QRS Axis', None), T], '74 - 52 - 57'),
    ([P, axis('QRS Axis', '52'), axis('R Axis', '10'), T], '74 - 52 - 57'),
])
def test_axes(annotations, expected):
    assert plotter(*annotations)._legend().split('\n')[-1].split(': ')[1] == expected


@pytest.mark.parametrize('interpretation, notice, expected', [
    (False, False, ''),
    (True, False, 'SINUS RHYTHM'),
    (False, True, NO_DIAGNOSTIC_USE_TEXT),
    (True, True, NO_DIAGNOSTIC_USE_TEXT + '\nSINUS RHYTHM'),
])
def test_notice(interpretation, notice, expected):
    p = plotter(Item(UnformattedTextValue='SINUS RHYTHM'))
    assert p._interpretation_text(interpretation, notice) == expected


def test_wrap_and_cap():
    lines = plotter(Item(UnformattedTextValue='word ' * 200))._interpretation_text(True, True).split('\n')
    assert len(lines) == INTERPRETATION_MAX_LINES
    assert max(map(len, lines)) <= INTERPRETATION_WRAP_WIDTH
    assert lines[0] == NO_DIAGNOSTIC_USE_TEXT and lines[-1].endswith('…')


def test_text_at_cap_is_not_marked():
    text = '\n'.join('abcdefghij'[:INTERPRETATION_MAX_LINES])
    assert plotter(Item(UnformattedTextValue=text))._interpretation_text(True, False) == text


@pytest.mark.parametrize('paper', ['a4', 'letter'])
def test_header_stays_on_page_and_off_grid(paper):
    with ECG(SAMPLE, paper=paper) as ecg:
        ecg.dicom.WaveformAnnotationSequence.append(Item(UnformattedTextValue='ABNORMAL ECG ' * 60))
        ecg.draw('3x4_1', interpretation=True, no_diagnostic_use=True)
        fig = ecg._plotter.fig
        fig.canvas.draw()
        for text in fig.texts[:3]:
            box = text.get_window_extent()
            assert box.y0 / fig.bbox.height > ecg._plotter._plot_top
            assert box.y1 <= fig.bbox.height and box.x1 <= fig.bbox.width


@pytest.mark.parametrize('flags', [[], ['--interpretation'], ['--no-diagnostic-use'],
                                   ['--interpretation', '--no-diagnostic-use']])
def test_cli(flags, tmp_path):
    out = tmp_path / 'ecg.svg'
    subprocess.run([sys.executable, os.path.join(ROOT, 'dicom-ecg-plot'), SAMPLE,
                    '--output', str(out)] + flags, check=True, cwd=ROOT)
    assert (NO_DIAGNOSTIC_USE_TEXT in out.read_text()) == ('--no-diagnostic-use' in flags)
