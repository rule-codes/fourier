public import Trigonometry

extension Fourier {
    public struct Goertzel<Scalar: BinaryFloatingPoint & Trigonometry.Circular> {
        public let frequency: Scalar

        @usableFromInline
        internal let coefficient: Scalar

        @inlinable
        public init(frequency: Scalar) {
            self.frequency = frequency
            let two: Scalar = 2
            self.coefficient = two * Scalar.cos(two * Scalar.pi * frequency)
        }
    }
}

extension Fourier.Goertzel: Sendable where Scalar: Sendable {}

extension Fourier.Goertzel {
    @inlinable
    public func power(of signal: some Swift.Sequence<Scalar>) -> Scalar {
        var first: Scalar = 0
        var second: Scalar = 0
        signal.forEach { sample in
            let next = sample + coefficient * first - second
            second = first
            first = next
        }
        return first * first + second * second - coefficient * first * second
    }
}

extension Fourier.Goertzel: Swift.Equatable where Scalar: Swift.Equatable {}
extension Fourier.Goertzel: Swift.Hashable where Scalar: Swift.Hashable {}
