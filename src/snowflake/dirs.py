""" Module containing settings for icecube dirs
"""
import getpass
import os

# USER is unset in some containers and batch jobs
USER = os.getenv('USER') or getpass.getuser()

FIG = os.path.join(os.getenv('HOME'), 'public_html', 'share', 'fig')
DATA = os.path.join(os.getenv('HOME'), 'projects', 'icecube', 'data')
CONDOR_JOB = os.path.join('/scratch', USER, 'condor')
CONDOR_OUT = os.path.join('/data', 'user', USER, 'condor')
