extension Fourier.Transform {
    @usableFromInline
    internal struct Bluestein: Sendable {
        @usableFromInline
        internal let chirp: [Complex.Number<Scalar>]

        @usableFromInline
        internal let response: [Complex.Number<Scalar>]

        @usableFromInline
        internal let inner: Fourier.Transform<Scalar>

        @usableFromInline
        internal init(count: Int) {
            var length = 1
            while length < 2 * count - 1 { length *= 2 }
            let chirp = (0..<count).map { k in Storage.root((k * k) % (2 * count), of: 2 * count) }
            var kernel = [Complex.Number<Scalar>](repeating: .zero, count: length)
            kernel[0] = chirp[0].conjugate
            chirp.indices.dropFirst().forEach { k in
                kernel[k] = chirp[k].conjugate
                kernel[length - k] = chirp[k].conjugate
            }
            let inner = Fourier.Transform<Scalar>(storage: Storage.shared(count: length))
            self.chirp = chirp
            self.response = inner.storage.forward(kernel)
            self.inner = inner
        }
    }
}

extension Fourier.Transform.Bluestein {
    @inlinable
    internal func forward(_ signal: [Complex.Number<Scalar>]) -> [Complex.Number<Scalar>] {
        var chirped = [Complex.Number<Scalar>](repeating: .zero, count: response.count)
        signal.indices.forEach { k in chirped[k] = signal[k] * chirp[k] }
        let spectrum = zip(inner.storage.forward(chirped), response).map { $0 * $1 }
        let convolution = inner.storage.inverse(spectrum)
        return signal.indices.map { convolution[$0] * chirp[$0] }
    }
}

extension Fourier.Transform {
    @usableFromInline
    internal init(storage: Storage) {
        self.storage = storage
    }
}
