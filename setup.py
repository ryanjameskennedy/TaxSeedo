import os
import re
import sys

try:
    from setuptools import setup, find_packages
except ImportError:
    sys.exit(
        'We need the Python library setuptools to be installed. '
        'Try runnning: python -m ensurepip'
    )

def read_metadata():
    init_path = os.path.join(os.path.abspath(os.path.dirname(__file__)), 'taxseedo/__init__.py')
    with open(init_path) as fin:
        hits = re.findall(r'__(\w+)__ ?= ?["\'](.+)["\']\n', fin.read())
    return {key: value for key, value in hits}

def long_description():
    with open('README.md', 'r') as fin:
        long_description = fin.read()
    return long_description

metadata = read_metadata()

setup(
    author='Ryan James Kennedy',
    author_email='ryan.kennedy@ntu.edu.sg',
    classifiers=[
        'Development Status :: 5 - Production/Stable',
        'Intended Audience :: Science/Research',
        'Natural Language :: English',
        'Programming Language :: Python :: 3',
        'Programming Language :: Python :: 3.6',
        'Programming Language :: Python :: 3.7',
        'Programming Language :: Python :: 3.8',
        'Programming Language :: Python :: 3.9',
        'Programming Language :: Python :: 3.10',
        'Topic :: Scientific/Engineering :: Bio-Informatics'
    ],
    description='A rapid microbial classification tool',
    entry_points={'console_scripts': ['taxseedo = taxseedo.__main__:main']},
    install_requires=['biopython', 'numpy', 'pandas', 'seaborn', 'matplotlib', 'scikit-learn', 'orthoani'],
    license=metadata['license'],
    long_description=long_description(),
    long_description_content_type='text/markdown',
    maintainer=metadata['maintainer'],
    maintainer_email=metadata['maintainer_email'],
    name=metadata['name'],
    packages=find_packages(),
    package_data={'taxseedo': ['VERSION', 'scripts/distance_visualisation.R']},
    include_package_data=True,
    python_requires=metadata['python_requires'],
    url=metadata['url'],
    version=metadata['version']
)
