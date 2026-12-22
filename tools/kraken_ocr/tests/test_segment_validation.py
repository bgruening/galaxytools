"""Check input errors that Planemo cannot assert before Galaxy starts a job."""

import unittest
from pathlib import Path
from types import SimpleNamespace

from galaxy.tool_util.loader import load_tool
from galaxy.tool_util.parser.parameter_validators import parse_xml_validators


class SegmentValidationTest(unittest.TestCase):
    def test_two_colour_rgb_collection_element(self):
        tool = load_tool(str(Path(__file__).resolve().parents[1] / "kraken_segment.xml"))
        images = tool.find(".//when[@value='boxes']//param[@name='images'][@type='data_collection']")
        self.assertIsNotNone(images)
        validators = parse_xml_validators(images)

        def validate_element(channels):
            image = SimpleNamespace(metadata=SimpleNamespace(channels=channels, num_unique_values=2))
            for validator in validators:
                validator.statically_validate(image)

        validate_element(1)
        with self.assertRaisesRegex(ValueError, "requires a single-channel image"):
            validate_element(3)
