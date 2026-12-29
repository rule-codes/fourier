# fourier

Use this package when you need the frequencies a stretch of samples is made of, or the samples back from their frequencies: spectra, convolution, filtering in frequency.

Class: atom.

Licence: AGPL 3.0 only, or the [commercial licence](https://rule.codes/licence), from €2,000 a year.

## Install

- `.package(url: "https://github.com/rule-codes/fourier", branch: "main")`
- `.product(name: "Fourier", package: "fourier")`

Module `Tagged` here has the same name as the one of pointfreeco/swift-tagged; to use both, write:

`.product(name: "Tagged", package: "swift-tagged", moduleAliases: ["Tagged": "PointFreeTagged"])`

## Products

- `Fourier` (library)

## Platforms

- macOS 27
- iOS 27
- tvOS 27
- watchOS 27
- visionOS 27

## Interface

### Fourier

- `Fourier` (enum)
- `Fourier.Cosine` (struct)
- `Fourier.Error` (enum)
- `Fourier.Goertzel` (struct)
- `Fourier.Transform` (struct)
