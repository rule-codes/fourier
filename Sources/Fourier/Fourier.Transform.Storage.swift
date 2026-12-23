internal import Synchronization

private enum Plans {}

extension Plans {
    // SAFETY: a lock, because plans are made on demand from any thread and a transform of a length shares one; the lock holds only a dictionary lookup and insert. Every object under a scalar's key is a Storage of that scalar, so the downcast needs no check.
    static let cache = Mutex<[ObjectIdentifier: [Int: AnyObject]]>([:])
}

extension Fourier.Transform {
    @usableFromInline
    internal final class Storage: Sendable {
        @usableFromInline
        internal let count: Int

        @usableFromInline
        internal let factors: [Int]

        @usableFromInline
        internal let roots: [Complex.Number<Scalar>]

        @usableFromInline
        internal let bluestein: Bluestein?

        @usableFromInline
        internal init(count: Int) {
            self.count = count
            if let factors = Self.factors(of: count) {
                self.factors = factors
                self.roots = Self.roots(of: count)
                self.bluestein = nil
            } else {
                self.factors = []
                self.roots = []
                self.bluestein = Bluestein(count: count)
            }
        }
    }
}

extension Fourier.Transform.Storage {
    @usableFromInline
    internal static func shared(count: Int) -> Fourier.Transform<Scalar>.Storage {
        let key = ObjectIdentifier(Scalar.self)
        let found = Plans.cache.withLock { plans in
            plans[key]?[count].map { unsafe unsafeDowncast($0, to: Fourier.Transform<Scalar>.Storage.self) }
        }
        if let found { return found }
        let made = Fourier.Transform<Scalar>.Storage(count: count)
        return Plans.cache.withLock { plans in
            if let found = plans[key]?[count] { return unsafe unsafeDowncast(found, to: Fourier.Transform<Scalar>.Storage.self) }
            plans[key, default: [:]][count] = made
            return made
        }
    }

    @usableFromInline
    internal static var largest: Int { 13 }

    @usableFromInline
    internal static func factors(of count: Int) -> [Int]? {
        var rest = count
        var result: [Int] = []
        result.reserveCapacity(Int.bitWidth - count.leadingZeroBitCount)
        while rest % 4 == 0 {
            result.append(4)
            rest /= 4
        }
        if rest % 2 == 0 {
            result.append(2)
            rest /= 2
        }
        var prime = 3
        while rest > 1, prime <= largest {
            while rest % prime == 0 {
                result.append(prime)
                rest /= prime
            }
            prime += 2
        }
        return rest == 1 ? result : nil
    }

    @usableFromInline
    internal static func roots(of count: Int) -> [Complex.Number<Scalar>] {
        guard count % 4 == 0 else { return (0..<count).map { root($0, of: count) } }
        let quarter = count / 4
        var roots = [Complex.Number<Scalar>](repeating: .zero, count: count)
        for place in 0...(quarter / 2) { roots[place] = root(place, of: count) }
        for place in (quarter / 2 + 1)..<Swift.max(quarter, quarter / 2 + 1) {
            let mirror = roots[quarter - place]
            roots[place] = Complex.Number(-mirror.imaginary.value, -mirror.real.value)
        }
        for place in 0..<quarter {
            let first = roots[place]
            roots[quarter + place] = Complex.Number(first.imaginary.value, -first.real.value)
            roots[2 * quarter + place] = Complex.Number(-first.real.value, -first.imaginary.value)
            roots[3 * quarter + place] = Complex.Number(-first.imaginary.value, first.real.value)
        }
        return roots
    }

    @usableFromInline
    internal static func root(_ r: Int, of d: Int) -> Complex.Number<Scalar> {
        let turn = ((r % d) + d) % d
        let quadrant = (4 * turn) / d
        let rest = (4 * turn) % d
        let cosine: Scalar
        let sine: Scalar
        if rest == 0 {
            cosine = 1
            sine = 0
        } else if 2 * rest == d {
            let half: Scalar = 0.5
            cosine = half.squareRoot()
            sine = cosine
        } else if 2 * rest < d {
            let angle = Scalar.pi / 2 * Scalar(rest) / Scalar(d)
            cosine = Scalar.cos(angle)
            sine = Scalar.sin(angle)
        } else {
            let angle = Scalar.pi / 2 * Scalar(d - rest) / Scalar(d)
            cosine = Scalar.sin(angle)
            sine = Scalar.cos(angle)
        }
        switch quadrant {
        case 0: return Complex.Number(cosine, -sine)
        case 1: return Complex.Number(-sine, -cosine)
        case 2: return Complex.Number(-cosine, sine)
        default: return Complex.Number(sine, cosine)
        }
    }
}

extension Fourier.Transform.Storage {
    @inlinable
    internal func forward(_ signal: [Complex.Number<Scalar>]) -> [Complex.Number<Scalar>] {
        if let bluestein {
            return bluestein.forward(signal)
        }
        var output = signal
        let general = factors.lazy.filter { $0 != 2 && $0 != 4 }.max() ?? 0
        var scratch = [Complex.Number<Scalar>](repeating: .zero, count: general)
        radix(signal, from: 0, stride: 1, into: &output, at: 0, count: count, factor: 0, scratch: &scratch)
        return output
    }

    @inlinable
    internal func inverse(_ spectrum: [Complex.Number<Scalar>]) -> [Complex.Number<Scalar>] {
        let length = Scalar(count)
        return forward(spectrum.map { $0.conjugate }).map { Complex.Number($0.real.value / length, -$0.imaginary.value / length) }
    }

    @inlinable
    internal func radix(
        _ input: [Complex.Number<Scalar>],
        from start: Int,
        stride: Int,
        into output: inout [Complex.Number<Scalar>],
        at offset: Int,
        count length: Int,
        factor: Int,
        scratch: inout [Complex.Number<Scalar>]
    ) {
        guard length > 1 else {
            output[offset] = input[start]
            return
        }
        let p = factors[factor]
        let m = length / p
        for j in 0..<p {
            radix(
                input,
                from: start + j * stride,
                stride: stride * p,
                into: &output,
                at: offset + j * m,
                count: m,
                factor: factor + 1,
                scratch: &scratch
            )
        }
        let step = count / length
        switch p {
        case 2:
            for k in 0..<m {
                let a = output[offset + k]
                let b = output[offset + m + k] * roots[k * step]
                output[offset + k] = a + b
                output[offset + m + k] = a - b
            }

        case 4:
            for k in 0..<m {
                let a0 = output[offset + k]
                let a1 = output[offset + m + k] * roots[k * step]
                let a2 = output[offset + 2 * m + k] * roots[2 * k * step]
                let a3 = output[offset + 3 * m + k] * roots[3 * k * step]
                let t0 = a0 + a2
                let t1 = a0 - a2
                let t2 = a1 + a3
                let d = a1 - a3
                let t3 = Complex.Number(d.imaginary.value, -d.real.value)
                output[offset + k] = t0 + t2
                output[offset + m + k] = t1 + t3
                output[offset + 2 * m + k] = t0 - t2
                output[offset + 3 * m + k] = t1 - t3
            }

        default:
            let turn = count / p
            for k in 0..<m {
                for j in 0..<p {
                    scratch[j] = output[offset + j * m + k] * roots[j * k * step]
                }
                for q in 0..<p {
                    output[offset + q * m + k] = (1..<p).reduce(scratch[0]) { sum, j in
                        sum + scratch[j] * roots[((j * q) % p) * turn]
                    }
                }
            }
        }
    }
}
