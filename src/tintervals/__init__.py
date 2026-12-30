"""A python package collecting  functions and tools to work with time intervals and to convert time data.

- `tintervals.intervals` Timetags and time intervals functions
- `tintervals.conversion` Time conversion functions
- `tintervals.cirt` BIPM Circular T intervals
- `tintervals.deadtime` Deadtime uncertainty functions
- `tintervals.rocitlinks` Handling optical link data
"""

from . import deadtime
from .cirt import *
from .conversion import *
from .intervals import *
