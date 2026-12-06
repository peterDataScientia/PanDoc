import unittest
from pandoc import heme_vina

def fixture(donor="NE2", distance=2.05, omit=None):
    lines=[]
    for name in heme_vina.TYPES:
        if name == omit:
            continue
        xyz={"FE":(0,0,0),"NA":(2,0,0),"NB":(-2,0,0),"NC":(0,2,0),"ND":(0,-2,0)}.get(name,(5,5,5))
        elem="FE" if name=="FE" else name[0]
        lines.append(f"HETATM{len(lines)+1:5d} {name:>4s} HEM A 605    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}{1:6.2f}{20:6.2f}          {elem:>2s}")
    res="CYS" if donor=="SG" else "HIS"
    elem=donor[0]
    lines.append(f"ATOM  {len(lines)+1:5d} {donor:>4s} {res} A 374    {0:8.3f}{0:8.3f}{distance:8.3f}{1:6.2f}{20:6.2f}          {elem:>2s}")
    return "\n".join(lines)+"\nEND\n"

class HemeTests(unittest.TestCase):
    def test_donors(self):
        for donor, template in [("NE2","HID"),("ND1","HIE"),("SG","CYX-")]:
            self.assertEqual(heme_vina.sites(fixture(donor))[0]["template"],template)
    def test_fail_closed(self):
        for pdb in [fixture(distance=5),fixture(omit="NA")]:
            with self.assertRaises(ValueError):
                heme_vina.sites(pdb)
        with self.assertRaises(ValueError):
            heme_vina.sites(fixture(),"A:999")
