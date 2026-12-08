#if canImport(Testing)
import Testing
import Primeorder

@Suite("Primeorder Swift Export Tests")
struct PrimeorderExportTests {
    @Test("Primeorder equation kinds export cleanly to Swift")
    func testPrimeorderExportSurface() throws {
        #expect(EquationKind.allCases.count == 3)
        #expect(EquationKind.MINUS_THREE.description == "MINUS_THREE")
        #expect(EquationKind.ZERO.description == "ZERO")
        #expect(EquationKind.GENERIC.description == "GENERIC")
        #expect(EquationKind.MINUS_THREE.rawValue == 0)
        #expect(EquationKind.ZERO.rawValue == 1)
        #expect(EquationKind.GENERIC.rawValue == 2)
    }
}
#elseif canImport(XCTest)
import XCTest
import Primeorder

final class PrimeorderExportTests: XCTestCase {
    func testPrimeorderExportSurface() throws {
        XCTAssertEqual(EquationKind.allCases.count, 3)
        XCTAssertEqual(EquationKind.MINUS_THREE.description, "MINUS_THREE")
        XCTAssertEqual(EquationKind.ZERO.description, "ZERO")
        XCTAssertEqual(EquationKind.GENERIC.description, "GENERIC")
        XCTAssertEqual(EquationKind.MINUS_THREE.rawValue, 0)
        XCTAssertEqual(EquationKind.ZERO.rawValue, 1)
        XCTAssertEqual(EquationKind.GENERIC.rawValue, 2)
    }
}
#endif
