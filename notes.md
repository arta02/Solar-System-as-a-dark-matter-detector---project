# what to do next

* write a python script, that generates the actual sequence of flybys that is read in by the flyby_c code
* the python script should use different seeds that are generated from system clock (import time...seed=int(time.time()))
* check the numerical acuracy/precision of the integrator - maybe adjust to our needs
* specify the output file via the command line (run_me.py outputfile.csv)
* specify the input file of the c code on the command line (flyby_c -i ouputfile.csv)
* avoid any path for reading file in c
* instead of params file: use command line options: flyby_c -i outputfile.csv -dt 0.25 -duration 100000 .... and good default values!)
* (or flyby_c outputfile.csv 0.25 10000 with a fixed sequence)
