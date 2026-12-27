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
            var phases: [Complex.Number<Scalar>] = []
            phases.reserveCapacity(length)
            for place in stride(from: 0, to: length, by: 1) {
                phases.append(Transform<Scalar>.Storage.root(place, of: 4 &* length))
            }
            self.phases = phases
        }
    }
}

extension Fourier.Cosine {
    @inlinable
    public func forward(_ signal: [Scalar]) throws(Fourier.Error) -> [Scalar] {
        guard signal.count == storage.count else { throw .count }
        guard signal.count == 8 else { return self.spectrum(of: signal) }
        return Self.array(Self.forward(Self.inline(signal)))
    }

    @inlinable
    public func inverse(_ spectrum: [Scalar]) throws(Fourier.Error) -> [Scalar] {
        guard spectrum.count == storage.count else { throw .count }
        guard spectrum.count == 8 else { return self.signal(of: spectrum) }
        return Self.array(Self.inverse(Self.inline(spectrum)))
    }

    @inlinable
    public func forward(square block: [Scalar]) throws(Fourier.Error) -> [Scalar] {
        guard holds(square: block) else { throw .count }
        guard storage.count == 8 else {
            return turned(turned(block, by: self.spectrum(of:)), by: self.spectrum(of:))
        }
        return Self.array(Self.forward(square: Self.inline(block)))
    }

    @inlinable
    public func inverse(square spectrum: [Scalar]) throws(Fourier.Error) -> [Scalar] {
        guard holds(square: spectrum) else { throw .count }
        guard storage.count == 8 else {
            return turned(turned(spectrum, by: self.signal(of:)), by: self.signal(of:))
        }
        return Self.array(Self.inverse(square: Self.inline(spectrum)))
    }
}

extension Fourier.Cosine {
    @inlinable
    internal func holds(square block: [Scalar]) -> Bool {
        let (area, overflow) = storage.count.multipliedReportingOverflow(by: storage.count)
        return !overflow && block.count == area
    }

    @inlinable
    @inline(__always)
    internal static func inline<let count: Int>(_ values: [Scalar]) -> InlineArray<count, Scalar> {
        var result = InlineArray<count, Scalar>(repeating: 0)
        for place in result.indices { result[place] = values.element(at: place) }
        return result
    }

    @inlinable
    @inline(__always)
    internal static func array<let count: Int>(_ values: InlineArray<count, Scalar>) -> [Scalar] {
        var result: [Scalar] = []
        result.reserveCapacity(count)
        for place in values.indices { result.append(values[place]) }
        return result
    }

    @inlinable
    internal func turned(_ block: [Scalar], by transform: ([Scalar]) -> [Scalar]) -> [Scalar] {
        let length = phases.count
        var result = block
        var rest = block[...]
        for row in 0..<length {
            var place = row
            for value in transform(Array(rest.prefix(length))) {
                result.set(value, at: place)
                place &+= length
            }
            rest = rest.dropFirst(length)
        }
        return result
    }

    @inlinable
    internal func spectrum(of signal: [Scalar]) -> [Scalar] {
        let length = storage.count
        var folded: [Complex.Number<Scalar>] = []
        folded.reserveCapacity(length)
        for place in stride(from: 0, to: length, by: 2) {
            folded.append(Complex.Number(signal.element(at: place)))
        }
        for place in stride(from: 2 &* (length / 2) &- 1, to: 0, by: -2) {
            folded.append(Complex.Number(signal.element(at: place)))
        }
        folded = storage.forward(folded)
        let two: Scalar = 2
        let scale = (two / Scalar(length)).squareRoot()
        var spectrum = zip(folded, phases).map { ($0 * $1).real.value * scale }
        spectrum.set(folded.element(at: 0).real.value / Scalar(length).squareRoot(), at: 0)
        return spectrum
    }

    @inlinable
    internal func signal(of spectrum: [Scalar]) -> [Scalar] {
        let length = storage.count
        let scale = (Scalar(length) / 2).squareRoot()
        var folded: [Complex.Number<Scalar>] = []
        folded.reserveCapacity(length)
        folded.append(Complex.Number(spectrum.element(at: 0) * Scalar(length).squareRoot()))
        for bin in stride(from: 1, to: length, by: 1) {
            let value = Complex.Number(spectrum.element(at: bin) * scale, -spectrum.element(at: length &- bin) * scale)
            folded.append(value * phases.element(at: bin).conjugate)
        }
        folded = storage.inverse(folded)
        var signal: [Scalar] = []
        signal.reserveCapacity(length)
        for place in stride(from: 0, to: length, by: 1) {
            let half = place / 2
            signal.append(folded.element(at: place.isMultiple(of: 2) ? half : length &- 1 &- half).real.value)
        }
        return signal
    }
}
