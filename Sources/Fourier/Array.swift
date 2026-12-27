extension Array {
    @inlinable
    internal func element(at place: Int) -> Element { self[place] }

    @inlinable
    internal mutating func set(_ element: Element, at place: Int) { self[place] = element }
}
