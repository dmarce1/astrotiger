import json
import unittest

from check_cartesian import catalog, compare, gtest


class CartesianChecks(unittest.TestCase):
    def test_google_test(self):
        xml = ('<testsuites tests="1"><testsuite name="Basis">'
               '<testcase classname="Basis" name="Lift" time="1" status="run" result="completed"/>'
               '</testsuite></testsuites>')
        baseline = gtest(xml)
        compare(baseline, gtest(xml.replace('time="1"', 'time="2"')))
        for change in (xml.replace("completed", "skipped"), xml.replace("Lift", "Drop"),
                       xml.replace('tests="1"', 'tests="2"'),
                       xml.replace("/>", "><failure/></testcase>")):
            with self.assertRaises(ValueError):
                compare(baseline, gtest(change))

    def test_catalog(self):
        row = dict(name="sod", driver="runHydro", available=True, default_order=3,
                   default_width=64, distributed_amr=True, distributed_amr_layouts=["patch"])
        data = dict(schema=1, build=dict(features=[]), distributed_amr_basis="dispatch",
                    problems=[row, dict(row, name="sedov")])
        baseline = catalog(json.dumps(data))
        data["problems"].reverse()
        compare(baseline, catalog(json.dumps(data)))
        for field, value in (("name", "sedov"), ("default_order", 2),
                             ("distributed_amr_layouts", []), ("available", False)):
            with self.subTest(field=field), self.assertRaises(ValueError):
                changed = [data["problems"][0], dict(row, **{field: value})]
                compare(baseline, catalog(json.dumps(dict(data, problems=changed))))


if __name__ == "__main__":
    unittest.main()
