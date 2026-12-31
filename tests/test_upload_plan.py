"""upload-plan.py with a simulated Kealahou program: nothing reaches CFHT."""

from contextlib import redirect_stdout
import copy
import importlib.util
import io
from pathlib import Path
import sys
import tempfile
import types
import unittest
from unittest.mock import patch

from astropy.table import Table

SCRIPT = Path(__file__).resolve().parents[1] / 'kealahou' / 'upload-plan.py'


def load_script():
    """Import the script with an empty requests module, so that it cannot use the network."""
    with patch.dict(sys.modules, {'requests': types.ModuleType('requests')}):
        spec = importlib.util.spec_from_file_location('upload_plan', SCRIPT)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
    return module


upload_plan = load_script()


def group(name, priority, template):
    component = dict(target_token='T-' + name, observing_template_token=template)
    return dict(token='G-' + name, og_priority=priority, single_observing_group=dict(
        observing_block=dict(observing_component=[component])))


class SimulatedProgram(upload_plan.KealahouProgram):
    """Keeps the targets and observing groups (OGs) of a program in memory."""

    def __init__(self, groups):
        super().__init__('LBNL', token='unused')
        self.groups = {og['token']: og for og in groups}
        self.sent_targets, self.sent_groups = [], []

    def _get(self, what):
        return dict(entity={
            'targets': [dict(name=token[2:], token='T-' + token[2:]) for token in self.groups],
            'observing-templates': [dict(name='M4376_0.6', token='OT-0.6'), dict(name='M4376_0.8', token='OT-0.8')],
            'observing-groups': copy.deepcopy(list(self.groups.values()))}[what])

    def create_or_update_target(self, target):
        self.sent_targets.append(target['name'])
        return dict(entity=dict(label='1'))

    def create_or_update_og(self, og):
        self.sent_groups.append(og['token'])
        self.groups[og['token']] = og
        return dict(entity=dict(label='1'))

    def state(self):
        """Priority and template of each group, by target."""
        result = {}
        for og in self.groups.values():
            component, = og['single_observing_group']['observing_block']['observing_component']
            name = component['target_token'].replace(self.run_id + '-FT-', 'T-')[2:]
            result[name] = og['og_priority'], component['observing_template_token']
        return result


class UploadPlanTests(unittest.TestCase):
    def upload(self, *options):
        program = SimulatedProgram([
            group('inactive', 'INACTIVE', 'OT-0.6'), group('active', 'MEDIUM', 'OT-0.6'),
            group('other-active', 'MEDIUM', 'OT-0.8'), group('other-inactive', 'INACTIVE', 'OT-0.8'),
            group('not-planned', 'MEDIUM', 'OT-0.6')])
        names = ['new', 'inactive', 'active', 'other-active', 'other-inactive']
        with tempfile.TemporaryDirectory() as temp:
            plan = Path(temp) / 'plan.fits'
            Table(dict(NAME=names, RA=[1.0] * 5, DEC=[2.0] * 5, MAG_AB=[24.3] * 5)).write(plan)
            with patch.object(upload_plan, 'KealahouProgram', lambda *args, **kwargs: program), \
                    patch('sys.argv', ['upload-plan.py', *options, str(plan)]), redirect_stdout(io.StringIO()):
                self.assertIsNone(upload_plan.main())
        self.assertEqual(program.sent_targets, ['new'])
        self.assertNotIn('G-active', program.sent_groups)
        self.assertEqual(program.sent_groups.count('G-other-inactive'), 1)
        return program.state()

    def test_every_planned_target_gets_the_requested_template(self):
        for options in ([], ['--no-reset-ogs']):
            state = self.upload(*options)
            not_planned = state.pop('not-planned')
            self.assertEqual(not_planned, ('MEDIUM' if options else 'INACTIVE', 'OT-0.6'))
            self.assertEqual(state, dict.fromkeys(
                ['new', 'inactive', 'active', 'other-active', 'other-inactive'], ('MEDIUM', 'OT-0.6')))


if __name__ == '__main__':
    unittest.main()
