public import Trigonometry

extension Fourier {
    public struct Cosine<Scalar: BinaryFloatingPoint & Trigonometry.Circular & Sendable>: Sendable {
        @usableFromInline
        internal let storage: Transform<Scalar>.Storage

        @usableFromInline
        internal let phases: [Complex.Number<Scalar>]

        @inlinable
        public init(count: Cardinal) throws(Fourier.Error) {
            let transform = try Transform<Scalar>(count: count)
            let length = transform.storage.count
            self.storage = transform.storage
            self.phases = (0..<length).map { Transform<Scalar>.Storage.root($0, of: 4 * length) }
        }
    }
}

extension Fourier.Cosine {
    @inlinable
    public func forward(_ signal: [Scalar]) throws(Fourier.Error) -> [Scalar] {
        guard signal.count == storage.count else { throw .count }
        guard signal.count == 8 else { return self.spectrum(of: signal) }
        let spectrum = Self.forward(InlineArray<8, Scalar> { signal[$0] })
        return spectrum.indices.map { spectrum[$0] }
    }

    @inlinable
    public func inverse(_ spectrum: [Scalar]) throws(Fourier.Error) -> [Scalar] {
        guard spectrum.count == storage.count else { throw .count }
        guard spectrum.count == 8 else { return self.signal(of: spectrum) }
        let signal = Self.inverse(InlineArray<8, Scalar> { spectrum[$0] })
        return signal.indices.map { signal[$0] }
    }

    @inlinable
    public func forward(square block: [Scalar]) throws(Fourier.Error) -> [Scalar] {
        guard holds(square: block) else { throw .count }
        guard storage.count == 8 else {
            return turned(turned(block, by: self.spectrum(of:)), by: self.spectrum(of:))
        }
        let spectrum = Self.forward(square: InlineArray<64, Scalar> { block[$0] })
        return spectrum.indices.map { spectrum[$0] }
    }

    @inlinable
    public func inverse(square spectrum: [Scalar]) throws(Fourier.Error) -> [Scalar] {
        guard holds(square: spectrum) else { throw .count }
        guard storage.count == 8 else {
            return turned(turned(spectrum, by: self.signal(of:)), by: self.signal(of:))
        }
        let block = Self.inverse(square: InlineArray<64, Scalar> { spectrum[$0] })
        return block.indices.map { block[$0] }
    }
}

extension Fourier.Cosine {
    @inlinable
    internal func holds(square block: [Scalar]) -> Bool {
        let (area, overflow) = storage.count.multipliedReportingOverflow(by: storage.count)
        return !overflow && block.count == area
    }

    @inlinable
    internal func turned(_ block: [Scalar], by transform: ([Scalar]) -> [Scalar]) -> [Scalar] {
        let length = storage.count
        var result = block
        for row in 0..<length {
            let line = transform(Array(block[(row * length)..<((row + 1) * length)]))
            for column in line.indices { result[column * length + row] = line[column] }
        }
        return result
    }

    @inlinable
    internal func spectrum(of signal: [Scalar]) -> [Scalar] {
        let length = storage.count
        let half = (length + 1) / 2
        let folded = storage.forward(
            (0..<length).map { place in
                Complex.Number(signal[place < half ? 2 * place : 2 * (length - place) - 1])
            }
        )
        let scale = (2 / Scalar(length)).squareRoot()
        var spectrum = zip(folded, phases).map { ($0 * $1).real.value * scale }
        spectrum[0] = folded[0].real.value / Scalar(length).squareRoot()
        return spectrum
    }

    @inlinable
    internal func signal(of spectrum: [Scalar]) -> [Scalar] {
        let length = storage.count
        let scale = (Scalar(length) / 2).squareRoot()
        var folded = phases.indices.map { bin in
            let mirror: Scalar = bin == 0 ? 0 : spectrum[length - bin]
            return Complex.Number(spectrum[bin] * scale, -mirror * scale) * phases[bin].conjugate
        }
        folded[0] = Complex.Number(spectrum[0] * Scalar(length).squareRoot())
        let signal = storage.inverse(folded)
        return signal.indices.map { place in
            signal[place.isMultiple(of: 2) ? place / 2 : length - 1 - place / 2].real.value
        }
    }
}
