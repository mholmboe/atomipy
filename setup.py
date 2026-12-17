from setuptools import setup, find_packages


setup(
    name="atomipy",
    version="1.1.1",
    packages=find_packages(),
    include_package_data=True,
    package_data={
        "atomipy": [
            "data/*.cif",
            "data/*.json",
            "data/*.csv",
            "data/*.txt",
            "ffparams/**/*.json",
            "ffparams/**/*.itp",
            "ffparams/**/*.md",
            "ffparams/**/*.prm",
            "ffparams/**/*.dat",
            "ffparams/**/*.atp",
            "ffparams/**/*.n2t",
            "ffparams/**/*.txt",
            "gromacs/templates/*.sh",
            # GROMACS force-field directories (e.g. amber14sb_OL24.ff for nucleic acids)
            "ffparams/**/*.rtp",
            "ffparams/**/*.r2b",
            "ffparams/**/*.arn",
            "ffparams/**/*.hdb",
            "ffparams/**/*.tdb",
            "ffparams/**/*.vsd",
            "ffparams/**/*.doc",
            "structures/**/*.cif",
            "structures/**/*.pdb",
            "structures/**/*.gro",
            "structures/**/*.dat",
            "structures/**/*.txt",
            # Ship the notices/licenses that bundled third-party data requires
            # (e.g. the Avogadro2 BSD-3 LICENSE for structures/molecules/).
            "structures/**/LICENSE",
            "structures/**/*.md",
        ],
    },
    install_requires=[
        "numpy>=1.18.0",
        "tqdm>=4.45.0",
        "numba>=0.50.0;python_version>='3.6'",  # Optional but recommended for performance
        "gemmi>=0.7.0",  # CIF import + symmetry expansion (bundled inorganic crystal library)
    ],
    extras_require={
        "xrd": [
            "matplotlib>=3.3.0",
            "scipy>=1.5.0",
        ],
        "cif": [  # kept for backward compatibility; gemmi is now a core dependency
            "gemmi>=0.7.0",
        ],
    },
    license="MIT",
    license_files=["LICENSE", "NOTICE"],
    author="Michael Holmboe",
    author_email="michael.holmboe@umu.se",
    description="A Python toolbox for molecular structure analysis and simulation with support for both orthogonal and triclinic periodic boundary conditions",
    long_description=open("README.md").read(),
    long_description_content_type="text/markdown",
    url="https://github.com/mholmboe/atomipy",
    classifiers=[
        "Programming Language :: Python :: 3",
        "License :: OSI Approved :: MIT License",
        "Operating System :: OS Independent",
        "Topic :: Scientific/Engineering :: Chemistry",
        "Topic :: Scientific/Engineering :: Physics",
        "Topic :: Scientific/Engineering :: Bio-Informatics",
        "Topic :: Scientific/Engineering :: Visualization", 
    ],
    python_requires=">=3.7",
    keywords="molecular dynamics, periodic boundary conditions, minerals, chemistry, physics, triclinic, distance calculations, bond detection",
)
