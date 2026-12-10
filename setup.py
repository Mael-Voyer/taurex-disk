import setuptools
from setuptools import find_packages
from setuptools import setup
import re, os

packages = find_packages(exclude=('tests', 'doc'))
provides = ['taurex_disk', ]

install_requires = ['taurex']

entry_points = {'taurex.plugins': 'taurex_disk = taurex_disk'}

setup(name='taurex_disk',
      author="Maël Voyer",
      author_email="mael.voyer@cea.fr",
      version="2.0",
      license="BSD",
      description='Bringing circumplanetary disk retrievals capabilities to TauREx. Enables simultaneous retrievals of both atmospheric properties and disk parameters.',
      packages=packages,
      entry_points=entry_points,
      provides=provides,
      install_requires=install_requires)
