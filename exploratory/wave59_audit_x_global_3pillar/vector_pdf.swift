import CoreGraphics
import CoreText
import Foundation

final class Diagram: NSObject, XMLParserDelegate {
    private let context: CGContext
    private let height: CGFloat = 230
    private var position = CGPoint.zero
    private var alignment = "start"
    private var pending: String? = nil
    private let font = CTFontCreateWithName("ArialMT" as CFString, 10, nil)

    init(destination: URL) {
        var bounds = CGRect(x: 0, y: 0, width: 456, height: 230)
        context = CGContext(destination as CFURL, mediaBox: &bounds, nil)!
    }

    func render(_ parser: XMLParser) {
        context.beginPDFPage(nil)
        precondition(parser.parse())
        context.endPDFPage()
        context.closePDF()
    }

    private func color(_ hex: String) -> CGColor {
        if hex == "white" { return CGColor(gray: 1, alpha: 1) }
        let rgb = UInt32(hex.dropFirst(), radix: 16)!
        return CGColor(red: CGFloat(rgb >> 16) / 255,
                       green: CGFloat((rgb >> 8) & 255) / 255,
                       blue: CGFloat(rgb & 255) / 255, alpha: 1)
    }

    func parser(_ parser: XMLParser, didStartElement name: String, namespaceURI: String?,
                qualifiedName: String?, attributes a: [String: String]) {
        func number(_ key: String, _ fallback: CGFloat = 0) -> CGFloat {
            guard let value = a[key], let parsed = Double(value) else { return fallback }
            return CGFloat(parsed)
        }
        switch name {
        case "rect":
            let width = number("width", 456)
            let extent = number("height", height)
            context.setFillColor(color(a["fill"]!))
            context.fill(CGRect(x: number("x"), y: height - number("y") - extent,
                                width: width, height: extent))
        case "path":
            let parts = a["d"]!.split(separator: " ")
            let x = CGFloat(Double(parts[1])!)
            context.setStrokeColor(color(a["stroke"]!))
            context.setLineWidth(0.7)
            context.move(to: CGPoint(x: x, y: height - CGFloat(Double(parts[2])!)))
            context.addLine(to: CGPoint(x: x, y: height - CGFloat(Double(parts[4])!)))
            context.strokePath()
        case "text":
            position = CGPoint(x: number("x"), y: height - number("y"))
            alignment = a["text-anchor"]!
            pending = ""
        default:
            break
        }
    }

    func parser(_ parser: XMLParser, foundCharacters text: String) {
        if pending != nil { pending!.append(text) }
    }

    func parser(_ parser: XMLParser, didEndElement name: String, namespaceURI: String?, qualifiedName: String?) {
        guard name == "text", let text = pending else { return }
        pending = nil
        let attributed = NSAttributedString(string: text, attributes: [
            NSAttributedString.Key(kCTFontAttributeName as String): font,
            NSAttributedString.Key(kCTForegroundColorAttributeName as String): color("#242d3a"),
        ])
        let line = CTLineCreateWithAttributedString(attributed)
        let width = CTLineGetTypographicBounds(line, nil, nil, nil)
        let shift = alignment == "end" ? width : alignment == "middle" ? width / 2 : 0
        context.textMatrix = .identity
        context.textPosition = CGPoint(x: position.x - shift, y: position.y)
        CTLineDraw(line, context)
    }
}

let arguments = CommandLine.arguments
precondition(arguments.count > 1)
for source in arguments.dropFirst() {
    let input = URL(fileURLWithPath: source)
    let xml = XMLParser(contentsOf: input)!
    let diagram = Diagram(destination: input.deletingPathExtension().appendingPathExtension("pdf"))
    xml.delegate = diagram
    diagram.render(xml)
}
