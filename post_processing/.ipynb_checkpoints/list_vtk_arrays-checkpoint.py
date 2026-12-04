"""List the data arrays stored in XML VTK files (.vtu internal mesh, .vtp boundary patches).

Usage:
    python list_vtk_arrays.py ../SST_func/VTK/SST_func_3000/internal.vtu
    python list_vtk_arrays.py ../SST_func/VTK/SST_func_3000/boundary/*.vtp
"""
import sys
import xml.etree.ElementTree as ET

for path in sys.argv[1:]:
    print(f"\n== {path}")
    root = ET.parse(path).getroot()
    for el in root.iter():
        tag = el.tag.split('}')[-1]
        if tag == 'Piece':
            print("  points:", el.get('NumberOfPoints'), " cells/polys:",
                  el.get('NumberOfCells') or el.get('NumberOfPolys'))
        elif tag in ('PointData', 'CellData'):
            print(f"  {tag}:")
            for da in el:
                print(f"    {da.get('Name'):<12} components = {da.get('NumberOfComponents', '1')}")
