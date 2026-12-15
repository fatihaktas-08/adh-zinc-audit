import sys
from iotbx import reflection_file_reader
from cctbx import miller
rf=reflection_file_reader.any_reflection_file(sys.argv[1])
arrs=rf.as_miller_arrays()
I=[a for a in arrs if 'intensity_meas' in a.info().label_string()][0]
S=[a for a in arrs if '_refln.status' in a.info().label_string()][0]
from cctbx.array_family import flex
F=S.customized_copy(data=flex.int([1 if str(x)=='f' else 0 for x in S.data()]))
I=I.map_to_asu(); F=F.map_to_asu()
I,F=I.common_sets(F)
print(I.size(), F.data().count(1) if hasattr(F.data(),'count') else '', set(list(F.data()))[:10] if False else '')
import collections; print(collections.Counter(list(F.data())).most_common(5))
mtz=I.as_mtz_dataset(column_root_label='IOBS')
mtz.add_miller_array(F,column_root_label='R-free-flags')
mtz.mtz_object().write(sys.argv[2])
