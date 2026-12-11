// Render the chart generator's deliberately small SVG subset into a vector PDF.
import Foundation
import CoreGraphics
import CoreText

final class Chart: NSObject, XMLParserDelegate {
    let context: CGContext
    let width: CGFloat
    let height: CGFloat
    var label = ""
    var textAttributes: [String:String]?

    init(_ context: CGContext, _ width: CGFloat, _ height: CGFloat) {
        self.context = context
        self.width = width
        self.height = height
    }

    private func color(_ value: String) -> CGColor {
        if value == "white" { return CGColor(gray: 1, alpha: 1) }
        guard value.hasPrefix("#"), let hex = UInt32(value.dropFirst(), radix: 16) else {
            fatalError("Unsupported chart color")
        }
        return CGColor(red: CGFloat((hex >> 16) & 255)/255,
                       green: CGFloat((hex >> 8) & 255)/255,
                       blue: CGFloat(hex & 255)/255, alpha: 1)
    }

    private func number(_ attrs: [String:String], _ key: String) -> CGFloat {
        guard let value = attrs[key], let parsed = Double(value) else {
            fatalError("Missing or invalid chart coordinate")
        }
        return CGFloat(parsed)
    }

    private func stroke(_ attrs: [String:String]) {
        context.setStrokeColor(color(attrs["stroke"]!))
        context.setLineWidth(number(attrs,"stroke-width"))
        let pattern = (attrs["stroke-dasharray"] ?? "").split(separator: " ").map { CGFloat(Double($0)!) }
        context.setLineDash(phase: 0, lengths: pattern)
        context.strokePath()
    }

    func parser(_ parser: XMLParser, didStartElement element: String,
                namespaceURI: String?, qualifiedName: String?, attributes a: [String:String]) {
        switch element {
        case "svg", "title":
            break
        case "rect":
            context.setFillColor(color(a["fill"]!))
            context.fill(CGRect(x: 0, y: 0, width: width, height: height))
        case "line":
            context.move(to: CGPoint(x: number(a,"x1"), y: number(a,"y1")))
            context.addLine(to: CGPoint(x: number(a,"x2"), y: number(a,"y2")))
            stroke(a)
        case "polyline":
            for (i,point) in a["points"]!.split(separator: " ").enumerated() {
                let xy = point.split(separator: ",").map { CGFloat(Double($0)!) }
                if i == 0 {
                    context.move(to: CGPoint(x: xy[0], y: xy[1]))
                } else {
                    context.addLine(to: CGPoint(x: xy[0], y: xy[1]))
                }
            }
            stroke(a)
        case "circle":
            let r = number(a,"r")
            let rect = CGRect(x: number(a,"cx")-r, y: number(a,"cy")-r, width: 2*r, height: 2*r)
            context.setFillColor(color(a["fill"]!))
            context.fillEllipse(in: rect)
            context.addEllipse(in: rect)
            stroke(a)
        case "text":
            label = ""
            textAttributes = a
        default:
            fatalError("Unsupported SVG element")
        }
    }

    func parser(_ parser: XMLParser, foundCharacters string: String) {
        if textAttributes != nil { label += string }
    }

    func parser(_ parser: XMLParser, didEndElement element: String,
                namespaceURI: String?, qualifiedName: String?) {
        guard element == "text", let a = textAttributes else { return }
        textAttributes = nil
        precondition(a["font-family"] == "Arial")
        let font = CTFontCreateWithName("ArialMT" as CFString,number(a,"font-size"),nil)
        precondition(CTFontCopyPostScriptName(font) as String == "ArialMT")
        let attrs: [NSAttributedString.Key:Any] = [
            NSAttributedString.Key(kCTFontAttributeName as String): font,
            NSAttributedString.Key(kCTForegroundColorAttributeName as String): color(a["fill"]!)
        ]
        let line = CTLineCreateWithAttributedString(NSAttributedString(string:label,attributes:attrs))
        let length = CTLineGetTypographicBounds(line,nil,nil,nil)
        let anchor = a["text-anchor"] == "middle" ? 0.5 : a["text-anchor"] == "end" ? 1.0 : 0.0
        context.saveGState()
        context.translateBy(x:number(a,"x"),y:number(a,"y"))
        if a["transform"] != nil { context.rotate(by: -.pi/2) }
        context.scaleBy(x:1,y:-1)
        context.textMatrix = .identity
        context.textPosition = CGPoint(x:-length*anchor,y:0)
        CTLineDraw(line,context)
        context.restoreGState()
    }
}

precondition(CommandLine.arguments.count == 5)
let source = URL(fileURLWithPath:CommandLine.arguments[1])
let destination = URL(fileURLWithPath:CommandLine.arguments[2])
let width = Double(CommandLine.arguments[3])!
let height = Double(CommandLine.arguments[4])!
var bounds = CGRect(x:0,y:0,width:width,height:height)
let context = CGContext(destination as CFURL, mediaBox: &bounds, nil)!
context.beginPDFPage(nil)
context.translateBy(x:0,y:height)
context.scaleBy(x:1,y:-1)
let chart = Chart(context,width,height)
let parser = XMLParser(contentsOf:source)!
parser.delegate = chart
precondition(parser.parse())
context.endPDFPage()
context.closePDF()
