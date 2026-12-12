-- Landscape pages in Word on US Letter paper, keeping the page-number footer.
-- Quarto's own landscape filter writes A4 pages without footers, so this one
-- handles the .landscape divs for Word and leaves PDF to Quarto.
-- rId9 and rId10 are the default and first-page footers of style-formal.docx.
local opening = true

local function section_end(landscape, first)
  local size = landscape
    and '<w:pgSz w:w="15840" w:h="12240" w:orient="landscape"/>'
    or '<w:pgSz w:w="12240" w:h="15840"/>'
  return pandoc.RawBlock('openxml', table.concat({
    '<w:p><w:pPr><w:sectPr>',
    '<w:footerReference w:type="default" r:id="rId9"/>',
    first and '<w:footerReference w:type="first" r:id="rId10"/>' or '',
    size,
    '<w:pgMar w:top="1440" w:right="1440" w:bottom="1440" w:left="1440" w:header="720" w:footer="720" w:gutter="0"/>',
    '<w:lnNumType w:countBy="1" w:restart="continuous"/>',
    first and '<w:pgNumType w:start="1"/>' or '',
    '<w:cols w:space="720"/>',
    first and '<w:titlePg/>' or '',
    '</w:sectPr></w:pPr></w:p>'
  }))
end

function Div(div)
  if not FORMAT:match('docx') or not div.classes:includes('landscape') then
    return nil
  end
  div.classes = div.classes:filter(function(c) return c ~= 'landscape' end)
  div.content:insert(1, section_end(false, opening))
  div.content:insert(section_end(true, false))
  opening = false
  return div
end
