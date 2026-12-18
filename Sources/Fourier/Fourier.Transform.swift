public import Trigonometry

extension Fourier {
    public struct Transform<Scalar: BinaryFloatingPoint & Trigonometry.Circular & Sendable>: Sendable {
        @usableFromInline
        internal let storage: Storage

        @inlinable
        public init(count: Cardinal) throws(Fourier.Error) {
            let length = Int(bitPattern: count)
            guard length > 0 else { throw .count }
            self.storage = Storage.shared(count: length)
        }
    }
}

extension Fourier.Transform {
    @inlinable
    public var count: Cardinal { Cardinal(UInt(storage.count)) }

    @inlinable
    public var bins: Cardinal { Cardinal(UInt(storage.count / 2 + 1)) }
}

extension Fourier.Transform {
    @inlinable
    public func forward(_ signal: [Complex.Number<Scalar>]) throws(Fourier.Error) -> [Complex.Number<Scalar>] {
        guard signal.count == storage.count else { throw .count }
        return storage.forward(signal)
    }

    @inlinable
    public func inverse(_ spectrum: [Complex.Number<Scalar>]) throws(Fourier.Error) -> [Complex.Number<Scalar>] {
        guard spectrum.count == storage.count else { throw .count }
        return storage.inverse(spectrum)
    }

    @inlinable
    public func forward(real signal: [Scalar]) throws(Fourier.Error) -> [Complex.Number<Scalar>] {
        guard signal.count == storage.count else { throw .count }
        let full = storage.forward(signal.map { Complex.Number($0) })
        return Array(full.prefix(storage.count / 2 + 1))
    }

    @inlinable
    public func inverse(real spectrum: [Complex.Number<Scalar>]) throws(Fourier.Error) -> [Scalar] {
        let length = storage.count
        let bins = length / 2 + 1
        guard spectrum.count == bins else { throw .count }
        let mirrored = spectrum[1..<(length + 1) / 2].reversed().map { $0.conjugate }
        return storage.inverse(spectrum + mirrored).map { $0.real.value }
    }
}
