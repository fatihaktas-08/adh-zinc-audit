import sys
from iotbx.cli_parser import run_program
from mmtbx.programs import polder
args=sys.argv[1:]
run_program(program_class=polder.Program, args=args)
