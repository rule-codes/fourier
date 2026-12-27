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
        internal let stages: [Stage]

        @usableFromInline
        internal let general: Int

        @usableFromInline
        internal let roots: [Complex.Number<Scalar>]

        @usableFromInline
        internal let bluestein: Bluestein?

        @usableFromInline
        internal init(count: Int) {
            self.count = count
            if let stages = Self.stages(of: count) {
                self.stages = stages
                self.general = stages.last.map { $0.radix.isMultiple(of: 2) ? 0 : $0.radix } ?? 0
                self.roots = Self.roots(of: count)
                self.bluestein = nil
            } else {
                self.stages = []
                self.general = 0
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
            plans[key]?[count].map(plan)
        }
        if let found { return found }
        let made = Fourier.Transform<Scalar>.Storage(count: count)
        return Plans.cache.withLock { plans in
            let kept = plans[key]?[count] ?? made
            plans[key, default: [:]][count] = kept
            return plan(kept)
        }
    }

    private static func plan(_ found: AnyObject) -> Fourier.Transform<Scalar>.Storage {
        unsafe unsafeDowncast(found, to: Fourier.Transform<Scalar>.Storage.self)
    }

    @usableFromInline
    internal static var largest: Int { 13 }

    @usableFromInline
    internal static func isHeld(_ count: Int) -> Bool { !count.multipliedReportingOverflow(by: 128).overflow }

    @usableFromInline
    internal static func stages(of count: Int) -> [Stage]? {
        var rest = count
        var step = 1
        var result: [Stage] = []
        result.reserveCapacity(Int.bitWidth - count.leadingZeroBitCount)
        while rest % 4 == 0 {
            rest /= 4
            result.append(Stage(radix: 4, span: rest, step: step))
            step &*= 4
        }
        if rest % 2 == 0 {
            rest /= 2
            result.append(Stage(radix: 2, span: rest, step: step))
            step &*= 2
        }
        var prime = 3
        while rest > 1, prime <= largest {
            while rest % prime == 0 {
                rest /= prime
                result.append(Stage(radix: prime, span: rest, step: step))
                step &*= prime
            }
            prime += 2
        }
        return rest == 1 ? result : nil
    }

    @usableFromInline
    internal static func roots(of count: Int) -> [Complex.Number<Scalar>] {
        var roots: [Complex.Number<Scalar>] = []
        roots.reserveCapacity(count)
        guard count % 4 == 0 else {
            for place in stride(from: 0, to: count, by: 1) { roots.append(root(place, of: count)) }
            return roots
        }
        let quarter = count / 4
        for place in stride(from: 0, through: quarter / 2, by: 1) { roots.append(root(place, of: count)) }
        while roots.count < quarter {
            let mirror = roots.element(at: quarter &- roots.count)
            roots.append(Complex.Number(-mirror.imaginary.value, -mirror.real.value))
        }
        while roots.count < count {
            let before = roots.element(at: roots.count &- quarter)
            roots.append(Complex.Number(before.imaginary.value, -before.real.value))
        }
        return roots
    }

    @usableFromInline
    internal static func root(_ r: Int, of d: Int) -> Complex.Number<Scalar> {
        let (quadrant, rest) = (4 &* r).quotientAndRemainder(dividingBy: d)
        let cosine: Scalar
        let sine: Scalar
        if rest == 0 {
            cosine = 1
            sine = 0
        } else if 2 &* rest == d {
            let half: Scalar = 0.5
            cosine = half.squareRoot()
            sine = cosine
        } else if 2 &* rest < d {
            let angle = Scalar.pi / 2 * Scalar(rest) / Scalar(d)
            cosine = Scalar.cos(angle)
            sine = Scalar.sin(angle)
        } else {
            let angle = Scalar.pi / 2 * Scalar(d &- rest) / Scalar(d)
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
        var scratch = [Complex.Number<Scalar>](repeating: .zero, count: Swift.max(0, general))
        radix(signal, from: 0, into: &output, at: 0, stage: 0, scratch: &scratch)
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
        into output: inout [Complex.Number<Scalar>],
        at offset: Int,
        stage: UInt,
        scratch: inout [Complex.Number<Scalar>]
    ) {
        guard stage < UInt(stages.count) else {
            output.set(input.element(at: start), at: offset)
            return
        }
        let current = stages[Int(stage)]
        let p = current.radix
        let m = current.span
        let step = current.step
        for j in stride(from: 0, to: p, by: 1) {
            radix(input, from: start &+ j &* step, into: &output, at: offset &+ j &* m, stage: stage + 1, scratch: &scratch)
        }
        switch p {
        case 2:
            for k in stride(from: 0, to: m, by: 1) {
                let first = offset &+ k
                let second = first &+ m
                let a = output.element(at: first)
                let b = output.element(at: second) * roots.element(at: k &* step)
                output.set(a + b, at: first)
                output.set(a - b, at: second)
            }

        case 4:
            for k in stride(from: 0, to: m, by: 1) {
                let first = offset &+ k
                let second = first &+ m
                let third = second &+ m
                let fourth = third &+ m
                let turn = k &* step
                let a0 = output.element(at: first)
                let a1 = output.element(at: second) * roots.element(at: turn)
                let a2 = output.element(at: third) * roots.element(at: 2 &* turn)
                let a3 = output.element(at: fourth) * roots.element(at: 3 &* turn)
                let t0 = a0 + a2
                let t1 = a0 - a2
                let t2 = a1 + a3
                let d = a1 - a3
                let t3 = Complex.Number(d.imaginary.value, -d.real.value)
                output.set(t0 + t2, at: first)
                output.set(t1 + t3, at: second)
                output.set(t0 - t2, at: third)
                output.set(t1 - t3, at: fourth)
            }

        default:
            for k in stride(from: 0, to: m, by: 1) {
                let first = offset &+ k
                for j in stride(from: 0, to: p, by: 1) {
                    scratch.set(output.element(at: first &+ j &* m) * roots.element(at: j &* k &* step), at: j)
                }
                for q in stride(from: 0, to: p, by: 1) {
                    var sum = scratch.element(at: 0)
                    var place = 0
                    for j in stride(from: 1, to: p, by: 1) {
                        place &+= q
                        if place >= p { place &-= p }
                        sum += scratch.element(at: j) * roots.element(at: place &* current.turn)
                    }
                    output.set(sum, at: first &+ q &* m)
                }
            }
        }
    }
}
