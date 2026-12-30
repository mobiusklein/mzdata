//! [`SpectrumWriter`] for the sending half of standard library channels.

use std::{
    io,
    sync::mpsc::{Sender, SyncSender},
};

use mzdata_bindata::{BuildArrayMapFrom, BuildFromArrayMap};
use mzdata_spectrum::{MultiLayerSpectrum, SpectrumLike};
use mzpeaks::{CentroidLike, DeconvolutedCentroidLike};

use super::SpectrumWriter;

impl<
        C: CentroidLike + Send + BuildArrayMapFrom + BuildFromArrayMap + Clone,
        D: DeconvolutedCentroidLike + Send + BuildArrayMapFrom + BuildFromArrayMap + Clone,
    > SpectrumWriter<C, D> for Sender<MultiLayerSpectrum<C, D>>
{
    fn write<S: SpectrumLike<C, D> + 'static>(&mut self, spectrum: &S) -> std::io::Result<usize> {
        let k = spectrum.index();
        let peaks = spectrum.peaks().cloned();
        let descr = spectrum.description().clone();
        let t = MultiLayerSpectrum::from_peaks_data_levels_and_description(peaks, descr);
        match self.send(t) {
            Ok(_) => Ok(k),
            Err(e) => Err(io::Error::new(io::ErrorKind::BrokenPipe, e.to_string())),
        }
    }

    fn write_owned<S: SpectrumLike<C, D> + 'static>(
        &mut self,
        spectrum: S,
    ) -> std::io::Result<usize> {
        let k = spectrum.index();
        let (peaks, description) = spectrum.into_peaks_and_description();
        let t = MultiLayerSpectrum::from_peaks_data_levels_and_description(peaks, description);
        match self.send(t) {
            Ok(_) => Ok(k),
            Err(e) => Err(io::Error::new(io::ErrorKind::BrokenPipe, e.to_string())),
        }
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }

    fn close(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

impl<
        C: CentroidLike + Send + BuildArrayMapFrom + BuildFromArrayMap + Clone,
        D: DeconvolutedCentroidLike + Send + BuildArrayMapFrom + BuildFromArrayMap + Clone,
    > SpectrumWriter<C, D> for SyncSender<MultiLayerSpectrum<C, D>>
{
    fn write<S: SpectrumLike<C, D> + 'static>(&mut self, spectrum: &S) -> std::io::Result<usize> {
        let k = spectrum.index();
        let peaks = spectrum.peaks().cloned();
        let descr = spectrum.description().clone();
        let t = MultiLayerSpectrum::from_peaks_data_levels_and_description(peaks, descr);
        match self.send(t) {
            Ok(_) => Ok(k),
            Err(e) => Err(io::Error::new(io::ErrorKind::BrokenPipe, e.to_string())),
        }
    }

    fn write_owned<S: SpectrumLike<C, D> + 'static>(
        &mut self,
        spectrum: S,
    ) -> std::io::Result<usize> {
        let k = spectrum.index();
        let (peaks, description) = spectrum.into_peaks_and_description();
        let t = MultiLayerSpectrum::from_peaks_data_levels_and_description(peaks, description);
        match self.send(t) {
            Ok(_) => Ok(k),
            Err(e) => Err(io::Error::new(io::ErrorKind::BrokenPipe, e.to_string())),
        }
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }

    fn close(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}
