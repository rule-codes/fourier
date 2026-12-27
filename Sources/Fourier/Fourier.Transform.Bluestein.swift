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
            let period = 2 &* count
            var length = 1
            while length < period &- 1 { length &*= 2 }
            var chirp: [Complex.Number<Scalar>] = []
            chirp.reserveCapacity(count)
            var square = 0
            for k in stride(from: 0, to: count, by: 1) {
                chirp.append(Storage.root(square, of: period))
                square &+= 2 &* k &+ 1
                if square >= period { square &-= period }
            }
            var kernel: [Complex.Number<Scalar>] = []
            kernel.reserveCapacity(length)
            for root in chirp { kernel.append(root.conjugate) }
            while kernel.count < length &- count &+ 1 { kernel.append(.zero) }
            for root in chirp.dropFirst().reversed() { kernel.append(root.conjugate) }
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
        var chirped: [Complex.Number<Scalar>] = []
        chirped.reserveCapacity(response.count)
        for (sample, root) in zip(signal, chirp) { chirped.append(sample * root) }
        while chirped.count < response.count { chirped.append(.zero) }
        let spectrum = zip(inner.storage.forward(chirped), response).map { $0 * $1 }
        let convolution = inner.storage.inverse(spectrum)
        return zip(convolution, chirp).map { $0 * $1 }
    }
}

extension Fourier.Transform {
    @usableFromInline
    internal init(storage: Storage) {
        self.storage = storage
    }
}
