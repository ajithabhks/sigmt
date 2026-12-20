[![PyPI version](https://img.shields.io/pypi/v/sigmt)](https://pypi.org/project/sigmt/)

# SigMT: An open-source Python package for magnetotelluric data processing

SigMT is an open-source Python package developed for the processing of magnetotelluric (MT) time series data to estimate MT impedance and tipper responses. The package enables data processing with minimal manual intervention by utilizing a Mahalanobis distance–based data selection tool. Final estimation is performed using a robust statistical approach. In addition, SigMT includes noise rejection tools such as coherency thresholding and polarization direction analysis to enhance the reliability of the estimated MT responses. 

The package currently supports Metronix and Phoenix (MTU-5C) time series formats through a graphical user interface.

## Installation

Open a terminal where Python is available. If you use Anaconda, activate your Conda environment first. On Windows, you can use Anaconda Prompt.

Type the following command to install SigMT.

```sh
pip install sigmt
```

After installation, type the following command to launch SigMT.

```sh
sigmt
```

## Updating SigMT

I recommend updating SigMT regularly to get the latest fixes and improvements.

In the same environment where you installed SigMT, type the following command to upgrade to the latest release.

```sh
pip install --upgrade sigmt
```

## Usage
* <a href="https://ajithabh.com/projects/sigmt/sigmt_metronix_user_guide.html" target="_blank">Read Metronix User Guide</a>
* <a href="https://ajithabh.com/projects/sigmt/sigmt_phoenix_user_guide.html" target="_blank">Read Phoenix User Guide</a>

## How to cite?
If you use SigMT for publication, please cite the following paper:

Ajithabh, K.S., Patro, P.K., 2023. SigMT: An open-source Python package for magnetotelluric data processing. Computers & Geosciences, 171, 105270. https://doi.org/10.1016/j.cageo.2022.105270

## Issues
If you have any questions, feedback, or suggestions regarding SigMT, feel free to open an issue.

## Contributing
If you would like to contribute to SigMT, please read the [contribution guidelines](CONTRIBUTING.md).

## Downloads
* <a href="https://cloud.geo-metronix.de/s/GcigJA3Zp8zTAif" target="_blank">Metronix Test Data Link</a>
  Download Northern_Mining.zip, use Sarıçam site in the ts folder.

## Contact details
* K. S. Ajithabh

  `Email:` sigmt.contact@gmail.com


