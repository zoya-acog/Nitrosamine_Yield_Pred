

"use client"

import { useEffect, useMemo, useRef, useState } from "react"
import { AgGridReact } from "ag-grid-react"
import { ModuleRegistry, AllCommunityModule } from 'ag-grid-community'
import "ag-grid-community/styles/ag-grid.css"
import "ag-grid-community/styles/ag-theme-alpine.css"
import type { ColDef, GridReadyEvent, GridApi } from "ag-grid-community"
import HtmlCellRenderer from "./html-cell-renderer"
import {
  DropdownMenu,
  DropdownMenuTrigger,
  DropdownMenuContent,
  DropdownMenuCheckboxItem,
} from "@/components/ui/dropdown-menu"
import { Button } from "@/components/ui/button"
import ExcelJS from 'exceljs'

ModuleRegistry.registerModules([AllCommunityModule])

interface DataTableProps {
  data: any[]
  resultType?: 'rule-based' | 'gat'
  hasGroundTruthColumn?: boolean
}

interface ImageModalProps {
  isOpen: boolean
  imageSrc: string
  onClose: () => void
}

function ImageModal({ isOpen, imageSrc, onClose }: ImageModalProps) {
  if (!isOpen) return null

  return (
    <div
      className="fixed inset-0 z-50 flex items-center justify-center p-4"
      style={{ backgroundColor: 'rgba(71, 85, 105, 0.9)' }}
      onClick={onClose}
    >
      <div className="relative max-w-4xl max-h-[90vh] overflow-hidden rounded-lg shadow-2xl bg-white">
        <button
          onClick={onClose}
          className="absolute top-3 right-3 z-10 bg-white rounded-full p-1.5 text-red-500 hover:text-red-700 hover:bg-red-50 shadow-md transition-all"
        >
          <svg
            width="20"
            height="20"
            viewBox="0 0 24 24"
            fill="none"
            xmlns="http://www.w3.org/2000/svg"
          >
            <path
              d="M18 6L6 18M6 6L18 18"
              stroke="currentColor"
              strokeWidth="2.5"
              strokeLinecap="round"
              strokeLinejoin="round"
            />
          </svg>
        </button>
        <img
          src={imageSrc}
          alt="Enlarged view"
          style={{
            width: '600px',
            height: '500px',
            objectFit: 'contain'
          }}
          className="max-w-full max-h-[90vh] object-contain"
          onClick={(e) => e.stopPropagation()}
        />
      </div>
    </div>
  )
}

export function DataTable({ data, resultType = 'rule-based', hasGroundTruthColumn = true }: DataTableProps) {
  const gridRef = useRef<AgGridReact>(null)
  const [gridApi, setGridApi] = useState<GridApi | null>(null)
  const [columnVisibility, setColumnVisibility] = useState<Record<string, boolean>>({})
  const [modalImage, setModalImage] = useState<string>("")
  const [isModalOpen, setIsModalOpen] = useState(false)
  const [isExporting, setIsExporting] = useState(false)

  useEffect(() => {
    console.log("DataTable received data:", data);
  }, [data]);

  const getColumnHeaderTransformations = (type: 'rule-based' | 'gat'): { [key: string]: string } => {
    if (type === 'rule-based') {
      return {
        'Sulfonamide': 'Sulfonamide (NH2)',
        'Sulfonamides': 'Sulfonamide (NHR)',
        'Secondary NH flanked by CO or SO2': 'Electron-deficient NH between CO/SO₂ groups',
        'Wrong cleavage on tertiary amine (N–CH2–Ar intact)': 'Benzyl group attached to tertiary amine',
        'Aromatic dialkyl tertiary amine': 'Aromatic ring bonded to tertiary amine (N-alkyl)',
        'Tertiary nitrogen (at atom ID)': 'Tertiary nitrogen',
        'Secondary nitrogen (at atom ID)': 'Secondary nitrogen',
        'pKa_25': 'pKa at 25 °C',
        'Base64 SVG': 'Structure',
        'base64_svg': 'Structure',
        'molecule_image_base64': 'Structure',
        'Ground Truth': 'Ground Truth',
        '2° amine w pKa > 9.5': '2° amine w pKa > 9.5',
        '3° amine w pKa > 9.5': '3° amine w pKa > 9.5',
      }
    } else if (type === 'gat') {
      return {
        'predictions': 'Is N nitrosatable?',
        'molecule_image_base64': 'Structure',
        'Name': 'Name',
        'Ground Truth': 'Ground Truth'
      }
    }
    return {}
  }

  const getColumnsToRemove = () => {
    if (resultType !== 'rule-based') return []
    return ['Tertiary N with CH2-aryl group']
  }

  const transformColumnHeader = (key: string) => {
    const transformations = getColumnHeaderTransformations(resultType)
    const columnsToRemove = getColumnsToRemove()
    
    if (columnsToRemove.includes(key)) {
      return null
    }
    
    if (transformations[key]) {
      return transformations[key]
    }
    
    const lowerKey = key.toLowerCase()
    const matchingTransformation = Object.keys(transformations).find(
      transformKey => transformKey.toLowerCase() === lowerKey
    )
    
    if (matchingTransformation) {
      return transformations[matchingTransformation]
    }
    
    const defaultTransformed = key.replace(/_/g, " ").replace(/\b\w/g, (l) => l.toUpperCase())
    return defaultTransformed
  }

  const processedData = useMemo(() => {
    if (!data || !Array.isArray(data) || data.length === 0) return data
    
    if (resultType !== 'rule-based') return data
    
    const columnsToRemove = getColumnsToRemove()
    
    const result = data.map(row => {
      const newRow = { ...row }
      columnsToRemove.forEach(column => {
        delete newRow[column]
      })
      return newRow
    })
    console.log("Processed data:", result);
    return result;
  }, [data, resultType])

  const findMatchingKey = (desiredKey: string, availableKeys: string[]): string | null => {
    if (availableKeys.includes(desiredKey)) {
      return desiredKey
    }
    
    const lowerDesired = desiredKey.toLowerCase()
    const exactMatch = availableKeys.find(key => key.toLowerCase() === lowerDesired)
    if (exactMatch) {
      return exactMatch
    }
    
    const partialMatch = availableKeys.find(key => 
      key.toLowerCase().includes(lowerDesired) || lowerDesired.includes(key.toLowerCase())
    )
    if (partialMatch) {
      return partialMatch
    }
    
    return null
  }

  useEffect(() => {
    if (processedData && processedData.length > 0) {
      const allKeys = Object.keys(processedData[0])
      
      console.log('Available data keys:', allKeys)
      
      let initialVisibility: Record<string, boolean> = {}

      if (resultType === 'rule-based') {
        const defaultVisibleKeys = ['name', 'score', 'likelihood', 'molecule_image_base64', 'base64_svg', 'Ground Truth']
        initialVisibility = allKeys.reduce((acc, key) => {
          acc[key] = defaultVisibleKeys.some(visibleKey => 
            key.toLowerCase() === visibleKey.toLowerCase()
          )
          return acc
        }, {} as Record<string, boolean>)
      } else {
        initialVisibility = allKeys.reduce((acc, key) => {
          acc[key] = key.toLowerCase() !== 'smiles' && (key !== 'Ground Truth' || hasGroundTruthColumn);
          return acc;
        }, {} as Record<string, boolean>);
      }

      setColumnVisibility(initialVisibility)
    }
  }, [processedData, resultType])

  const handleImageClick = (imageSrc: string) => {
    setModalImage(imageSrc)
    setIsModalOpen(true)
  }

  const closeModal = () => {
    setIsModalOpen(false)
    setModalImage("")
  }

  const EnhancedHtmlCellRenderer = (params: any) => {
    return (
      <div
        onClick={(e) => {
          const target = e.target as HTMLElement
          if (target.tagName === 'IMG') {
            const img = target as HTMLImageElement
            handleImageClick(img.src)
          }
        }}
        className="cursor-pointer"
      >
        <HtmlCellRenderer {...params} />
      </div>
    )
  }

  const columnDefs: ColDef[] = useMemo(() => {
    if (!processedData || processedData.length === 0) {
      return []
    }

    const availableKeys = Object.keys(processedData[0])
    console.log('Available keys for column mapping:', availableKeys)
    
    let baseColumns: ColDef[] = []

    if (resultType === 'gat') {
      let gatOrder = ['molecule_image_base64', 'Name', 'SMILES', 'Ground Truth', 'predictions'];
      if (!hasGroundTruthColumn) {
        gatOrder = gatOrder.filter(col => col !== 'Ground Truth');
      }
      
      gatOrder.forEach(desiredKey => {
        const actualKey = findMatchingKey(desiredKey, availableKeys)
        if (actualKey) {
          baseColumns.push({
            field: actualKey,
            sortable: true,
            filter: true,
            resizable: true,
            minWidth: 100,
            hide: !columnVisibility[actualKey],
            headerTooltip: "Drag to resize column",
            headerName: transformColumnHeader(actualKey) ?? actualKey,
            cellClass: 'custom-cell',
            headerClass: 'custom-header',
            autoHeight: true,
            wrapText: true,
            valueFormatter: params => params.value || '',
            cellStyle: { whiteSpace: 'nowrap', overflow: 'hidden', textOverflow: 'ellipsis' },
            ...(actualKey.toLowerCase().includes('base64') && { cellRenderer: EnhancedHtmlCellRenderer, minWidth: 200 }),
            ...(actualKey.toLowerCase().includes('predictions') && { cellRenderer: EnhancedHtmlCellRenderer, minWidth: 200 }),
          });
        }
      });
    } else {
      const ruleBasedOrder = ['Name', 'Score', 'Ground Truth', 'Likelihood', 'Molecule Image Base64'];
      
      ruleBasedOrder.forEach(desiredKey => {
        const actualKey = findMatchingKey(desiredKey, availableKeys)
        if (actualKey) {
          console.log(`Mapping desired key "${desiredKey}" to actual key "${actualKey}"`)
          baseColumns.push({
            field: actualKey,
            sortable: true,
            filter: true,
            resizable: true,
            minWidth: 100,
            hide: !columnVisibility[actualKey],
            headerTooltip: "Drag to resize column",
            headerName: transformColumnHeader(actualKey) ?? actualKey,
            cellClass: 'custom-cell',
            headerClass: 'custom-header',
            autoHeight: true,
            wrapText: true,
            valueFormatter: params => {
              if (params.value === 0) return "0.0";
              if (params.value === null || params.value === undefined || params.value === "") return "";
              return String(params.value);
            },
            cellStyle: { whiteSpace: 'nowrap', overflow: 'hidden', textOverflow: 'ellipsis' },
            ...(actualKey.toLowerCase().includes('base64') && { cellRenderer: EnhancedHtmlCellRenderer, minWidth: 200 }),
          });
        }
      });
    }

    const processedKeys = baseColumns.map(col => col.field)
    const remainingKeys = availableKeys.filter(key => !processedKeys.includes(key));
    
    console.log('Adding remaining keys:', remainingKeys)
    
    remainingKeys.forEach(key => {
      const transformedHeader = transformColumnHeader(key);
      if (transformedHeader === null) return;

      console.log(`Adding remaining column: ${key} with header: ${transformedHeader}`)
      
      baseColumns.push({
        field: key,
        sortable: true,
        filter: true,
        resizable: true,
        minWidth: 100,
        hide: !columnVisibility[key],
        headerTooltip: "Drag to resize column",
        headerName: transformedHeader,
        cellClass: 'custom-cell',
        headerClass: 'custom-header',
        autoHeight: true,
        wrapText: true,
        valueFormatter: params => {
          if (params.value === 0) return "0.0";
          if (params.value === null || params.value === undefined || params.value === "") return "";
          return String(params.value);
        },
        cellStyle: { whiteSpace: 'nowrap', overflow: 'hidden', textOverflow: 'ellipsis' },
        ...(key.toLowerCase().includes('structure') ? { cellRenderer: EnhancedHtmlCellRenderer, minWidth: 200 } : {}),
        ...(key.toLowerCase().includes('base64_svg') ? { cellRenderer: EnhancedHtmlCellRenderer, minWidth: 200 } : {}),
        ...(key.toLowerCase().includes('molecule_image_base64') ? { cellRenderer: EnhancedHtmlCellRenderer, minWidth: 200 } : {}),
        ...(key.toLowerCase().includes("nitrostable") ? { cellRenderer: EnhancedHtmlCellRenderer, minWidth: 200 } : {}),
      });
    });

    console.log('Final column definitions:', baseColumns.map(col => ({ field: col.field, headerName: col.headerName })))
    
    return baseColumns;
  }, [processedData, columnVisibility, resultType])

  const defaultColDef: ColDef = {
    flex: 1,
    sortable: true,
    filter: true,
    resizable: true,
    floatingFilter: true,
    suppressAutoSize: true,
    cellClass: 'custom-cell',
    wrapText: true,
  }

  const onGridReady = (params: GridReadyEvent) => {
    setGridApi(params.api)
    params.api.sizeColumnsToFit()
  }

  const base64ToBuffer = (base64: string): ArrayBuffer => {
    const base64Data = base64.includes(',') ? base64.split(',')[1] : base64
    const binaryString = atob(base64Data)
    const bytes = new Uint8Array(binaryString.length)
    for (let i = 0; i < binaryString.length; i++) {
      bytes[i] = binaryString.charCodeAt(i)
    }
    return bytes.buffer
  }

  const exportToExcel = async () => {
  if (!gridApi || !processedData || processedData.length === 0) {
    console.log("No data to export");
    return;
  }

  setIsExporting(true);

  try {
    const workbook = new ExcelJS.Workbook();
    const worksheet = workbook.addWorksheet('Results');

    const visibleColumns = columnDefs.filter(col => !col.hide && col.field);
    console.log('Visible columns:', visibleColumns.map(c => c.headerName));

    const headerRow = worksheet.addRow(visibleColumns.map(col => col.headerName || col.field || ''));
    headerRow.font = { bold: true, size: 12 };
    headerRow.fill = { type: 'pattern', pattern: 'solid', fgColor: { argb: 'FFE0E7EF' } };
    headerRow.eachCell((cell) => {
      cell.border = { top: { style: 'thin' }, left: { style: 'thin' }, bottom: { style: 'thin' }, right: { style: 'thin' } };
    });

    const imageColumnIndices: number[] = [];
    const textWithLineBreaksColumnIndices: number[] = [];
    visibleColumns.forEach((col, index) => {
      const field = col.field?.toLowerCase() || '';
      if (field.includes('structure') || field.includes('base64') || field.includes('image')) {
        imageColumnIndices.push(index);
        console.log(`Image column found: ${col.headerName} at index ${index}`);
      } else if (field.includes('predictions')) {
        textWithLineBreaksColumnIndices.push(index);
        console.log(`Text with line breaks column found: ${col.headerName} at index ${index}`);
      }
    });
    console.log('Detected image columns:', imageColumnIndices);
    console.log('Detected text with line breaks columns:', textWithLineBreaksColumnIndices);

    for (let rowIndex = 0; rowIndex < processedData.length; rowIndex++) {
      const rowData = processedData[rowIndex];
      const excelRowNumber = rowIndex + 2; // Row 2 for first data row

      const excelRow = worksheet.addRow(
        visibleColumns.map((col, colIndex) => {
          const field = col.field || '';
          let value = rowData[field];

          if (textWithLineBreaksColumnIndices.includes(colIndex)) {
            // Replace <br> with newline for Excel
            return value !== null && value !== undefined ? String(value).replace(/<br>/g, '\n') : '';
          } else if (imageColumnIndices.includes(colIndex)) {
            // For image columns, return empty string in the cell, image will be added separately
            return '';
          }
          return value !== null && value !== undefined ? String(value) : '';
        })
      );

      excelRow.height = 250; // Increased row height to accommodate larger images
      excelRow.eachCell((cell, colNumber) => {
        cell.border = { top: { style: 'thin' }, left: { style: 'thin' }, bottom: { style: 'thin' }, right: { style: 'thin' } };
        if (!imageColumnIndices.includes(colNumber - 1)) {
          cell.alignment = { horizontal: 'center', vertical: 'middle' };
        }
      });

      // Add images immediately after adding the row
      for (const colIndex of imageColumnIndices) {
  const field = visibleColumns[colIndex].field || '';
  const base64Data = rowData[field];

  if (
    base64Data &&
    typeof base64Data === 'string' &&
    (base64Data.startsWith('data:image') || base64Data.startsWith('iVBOR'))
  ) {
    const processedBase64 = base64Data.startsWith('data:image')
      ? (base64Data.includes(',') ? base64Data.split(',')[1] : base64Data)
      : base64Data;

    try {
      const imageBuffer = base64ToBuffer(processedBase64);
      let extension = base64Data.match(/data:image\/(\w+);/)?.[1] || 'png';
      if (extension === 'jpg') extension = 'jpeg';
      const imageId = workbook.addImage({
        buffer: imageBuffer,
        extension: extension as 'png' | 'jpeg' | 'gif'
      });

      // 🧩 Large, cleanly contained image settings
      const imageWidth = 260;    // bigger image
      const imageHeight = 260;   // proportional height
      const colWidth = 48;       // wide enough to contain 260px without overlap

      worksheet.getColumn(colIndex + 1).width = colWidth;

      // Center image slightly inside the cell
      worksheet.addImage(imageId, {
        tl: { col: colIndex + 0.15, row: excelRowNumber - 0.8 }, // keeps margins
        ext: { width: imageWidth, height: imageHeight }
      });

      console.log(`✅ Added large image at Row ${excelRowNumber}, Col ${colIndex + 1}`);
    } catch (err) {
      console.error(`❌ Image error Row ${excelRowNumber}, Col ${colIndex}:`, err);
    }
  }
}

    }

    visibleColumns.forEach((col, index) => {
      if (!imageColumnIndices.includes(index)) {
        const column = worksheet.getColumn(index + 1);
        let maxLength = (col.headerName?.length || 10);
        processedData.forEach(row => {
          const cellValue = row[col.field || ''];
          if (cellValue) maxLength = Math.max(maxLength, String(cellValue).length);
        });
        column.width = Math.min(maxLength + 2, 50);
      }
    });

    worksheet.views = [{ state: 'frozen', xSplit: 0, ySplit: 1 }];

    const buffer = await workbook.xlsx.writeBuffer();
    const blob = new Blob([buffer], { type: 'application/vnd.openxmlformats-officedocument.spreadsheetml.sheet' });
    const fileName = resultType === 'rule-based' ? "chemical-analysis-results-rule-based.xlsx" : "chemical-analysis-results.xlsx";
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = fileName;
    document.body.appendChild(a);
    a.click();
    document.body.removeChild(a);
    URL.revokeObjectURL(url);

    console.log("✅ Excel export completed successfully!");
  } catch (error) {
    console.error("❌ Error exporting to Excel:", error);
  } finally {
    setIsExporting(false);
  }
};

  const toggleColumnVisibility = (field: string) => {
    setColumnVisibility(prev => ({ ...prev, [field]: !prev[field] }))
  }

  if (!processedData || !Array.isArray(processedData) || processedData.length === 0) {
    return (
      <div className="text-center py-8 text-gray-500">
        <div>No data to display</div>
      </div>
    )
  }

  return (
    <div className="space-y-4">
      <div className="flex justify-between items-center mb-2">
        <div className="text-sm text-gray-600">
          Displaying results for {processedData.length} molecules
          {resultType === 'rule-based' && (
            <span className="ml-2 px-2 py-1 bg-blue-100 text-blue-800 rounded-md text-xs">
              Knowledge-based Model
            </span>
          )}
          {resultType === 'gat' && (
            <span className="ml-2 px-2 py-1 bg-green-100 text-green-800 rounded-md text-xs">
              GAT Model
            </span>
          )}
        </div>
        <div className="flex items-center gap-2">
          <DropdownMenu>
            <DropdownMenuTrigger asChild>
              <Button variant="outline" className="px-3 py-1 text-sm">
                Select Columns
              </Button>
            </DropdownMenuTrigger>
            <DropdownMenuContent className="max-h-96 overflow-y-auto">
              {Object.keys(columnVisibility).map((field) => {
                const displayName = transformColumnHeader(field)
                if (displayName === null) return null
                
                return (
                  <DropdownMenuCheckboxItem
                    key={field}
                    checked={columnVisibility[field]}
                    onCheckedChange={() => toggleColumnVisibility(field)}
                    onSelect={(e) => e.preventDefault()}
                  >
                    {displayName}
                  </DropdownMenuCheckboxItem>
                )
              })}
            </DropdownMenuContent>
          </DropdownMenu>
          <Button
            onClick={exportToExcel}
            variant="outline"
            className="px-3 py-1 text-sm"
            disabled={isExporting}
          >
            {isExporting ? (
              <>
                <div className="animate-spin rounded-full h-4 w-4 border-b-2 border-gray-600 mr-2" />
                Exporting...
              </>
            ) : (
              'Export to Excel'
            )}
          </Button>
        </div>
      </div>
      <div className="ag-theme-alpine-custom w-full h-[600px] border rounded-xl shadow-lg overflow-hidden">
        <AgGridReact
          ref={gridRef}
          rowData={processedData}
          columnDefs={columnDefs}
          defaultColDef={defaultColDef}
          pagination={true}
          paginationPageSize={50}
          suppressCellFocus={true}
          enableCellTextSelection={true}
          onGridReady={onGridReady}
          domLayout="normal"
          animateRows={true}
          rowSelection="multiple"
          headerHeight={48}
          suppressMovableColumns={true}
          onFirstDataRendered={(params) => {
            params.api.sizeColumnsToFit()
          }}
        />
      </div>

      <ImageModal
        isOpen={isModalOpen}
        imageSrc={modalImage}
        onClose={closeModal}
      />

      <style jsx global>{`
        .ag-theme-alpine-custom {
          --ag-foreground-color: #1f2937;
          --ag-background-color: #ffffff;
          --ag-header-background-color: #f8fafc;
          --ag-header-foreground-color: #1e293b;
          --ag-row-hover-background-color: #f0f9ff;
          --ag-selected-row-background-color: #dbeafe;
          --ag-border-color: #e2e8f0;
          --ag-header-height: 48px;
          --ag-row-height: 200px;
          --ag-font-size: 14px;
          --ag-font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, Oxygen, Ubuntu, Cantarell, 'Open Sans', 'Helvetica Neue', sans-serif;
          --ag-cell-horizontal-padding: 16px;
          --ag-grid-size: 8px;
          --ag-row-border-color: #f1f5f9;
        }

        .ag-theme-alpine-custom .ag-header-cell {
          background: linear-gradient(135deg, #f8fafc 0%, #f1f5f9 100%);
          border-bottom: 2px solid #e2e8f0;
          font-weight: 600;
          color: #1e293b;
          padding: 0 16px;
          display: flex;
          align-items: center;
        }

        .ag-theme-alpine-custom .ag-header-cell:hover {
          background: linear-gradient(135deg, #f1f5f9 0%, #e2e8f0 100%);
        }

        .ag-theme-alpine-custom .custom-header {
          border-right: 1px solid #e2e8f0;
        }

        .ag-theme-alpine-custom .ag-cell {
          padding: 8px 16px;
          line-height: 26px;
          border-bottom: 1px solid #f1f5f9;
          border-right: 1px solid #f8fafc;
          display: flex;
          align-items: center;
        }

        .ag-theme-alpine-custom .custom-cell {
          transition: all 0.2s ease;
        }

        .ag-theme-alpine-custom .ag-row {
          transition: all 0.2s ease;
        }

        .ag-theme-alpine-custom .ag-row:hover {
          background-color: #f0f9ff;
          box-shadow: 0 1px 3px rgba(59, 130, 246, 0.1);
        }

        .ag-theme-alpine-custom .ag-row-selected {
          background-color: #dbeafe !important;
          border-left: 3px solid #3b82f6;
        }

        .ag-theme-alpine-custom .ag-paging-panel {
          padding: 32px 32px 32px 32px;
          background: linear-gradient(90deg, #f0f9ff 0%, #e0e7ef 100%);
          border-top: 2px solid #e2e8f0;
          border-radius: 0 0 1rem 1rem;
          box-shadow: 0 -2px 8px 0 rgba(59,130,246,0.04);
          display: flex;
          align-items: center;
          justify-content: center;
          gap: 16px;
        }

        .ag-theme-alpine-custom .ag-paging-button {
          color: #2563eb;
          background: #f8fafc;
          border-radius: 9999px;
          padding: 0.75rem 1.25rem;
          margin: 0 6px;
          font-weight: 700;
          font-size: 1.15rem;
          box-shadow: 0 2px 8px rgba(59,130,246,0.08);
          border: 2px solid #e0e7ef;
          transition: all 0.18s cubic-bezier(.4,0,.2,1);
          outline: none;
          display: flex;
          align-items: center;
          gap: 0.5rem;
        }

        .ag-theme-alpine-custom .ag-paging-button svg {
          width: 1.25em;
          height: 1.25em;
          stroke-width: 2.5;
          color: #2563eb;
          transition: color 0.2s;
        }

        .ag-theme-alpine-custom .ag-paging-button:hover:not(.ag-disabled),
        .ag-theme-alpine-custom .ag-paging-button:focus:not(.ag-disabled) {
          background: #dbeafe;
          color: #1d4ed8;
          border-color: #93c5fd;
          box-shadow: 0 4px 16px 0 rgba(59,130,246,0.13);
          transform: translateY(-2px) scale(1.06);
        }

        .ag-theme-alpine-custom .ag-paging-button:hover:not(.ag-disabled) svg,
        .ag-theme-alpine-custom .ag-paging-button:focus:not(.ag-disabled) svg {
          color: #1d4ed8;
        }

        .ag-theme-alpine-custom .ag-paging-button.ag-disabled {
          opacity: 0.5;
          cursor: not-allowed;
          background: #f1f5f9;
          color: #94a3b8;
          border-color: #e0e7ef;
          box-shadow: none;
        }

        .ag-theme-alpine-custom .ag-paging-number {
          color: #1e293b;
          font-weight: 700;
          font-size: 1.1rem;
          margin: 0 10px;
          background: #e0e7ef;
          border-radius: 0.5rem;
          padding: 10px 18px;
          box-shadow: 0 1px 2px rgba(59,130,246,0.04);
          transition: background 0.2s, color 0.2s;
        }

        .ag-theme-alpine-custom .ag-paging-number.ag-paging-number-current {
          background: #2563eb;
          color: #fff;
          box-shadow: 0 2px 8px 0 rgba(59,130,246,0.12);
          border: 2px solid #2563eb;
          transform: scale(1.10);
        }

        .ag-theme-alpine-custom .ag-floating-filter {
          padding: 4px 8px;
          border: 1px solid #e2e8f0;
          border-radius: 4px;
          background-color: #ffffff;
          box-shadow: 0 1px 2px rgba(0, 0, 0, 0.05);
          transition: all 0.2s ease;
        }

        .ag-theme-alpine-custom .ag-floating-filter:focus-within {
          border-color: #3b82f6;
          box-shadow: 0 0 0 2px rgba(59, 130, 246, 0.2);
        }

        .ag-theme-alpine-custom .ag-floating-filter-input {
          font-size: 14px;
          color: #1f2937;
          outline: none;
          padding: 2px 6px;
          width: 100%;
        }

        .ag-theme-alpine-custom .ag-floating-filter-button {
          background: #f8fafc;
          border: 1px solid #e2e8f0;
          border-radius: 4px;
          padding: 2px 6px;
          color: #1e293b;
          transition: all 0.2s ease;
        }

        .ag-theme-alpine-custom .ag-floating-filter-button:hover {
          background: #f0f9ff;
          border-color: #93c5fd;
          color: #2563eb;
        }

        .ag-theme-alpine-custom .ag-pinned-left-header,
        .ag-theme-alpine-custom .ag-pinned-left-cols-container {
          border-right: 2px solid #e2e8f0;
          box-shadow: 2px 0 4px rgba(0, 0, 0, 0.05);
        }

        .ag-theme-alpine-custom .ag-pinned-left-header {
          background: linear-gradient(135deg, #fafbfc 0%, #f3f4f6 100%);
        }

        .ag-theme-alpine-custom .ag-body-horizontal-scroll-viewport::-webkit-scrollbar,
        .ag-theme-alpine-custom .ag-body-vertical-scroll-viewport::-webkit-scrollbar {
          width: 8px;
          height: 8px;
        }

        .ag-theme-alpine-custom .ag-body-horizontal-scroll-viewport::-webkit-scrollbar-track,
        .ag-theme-alpine-custom .ag-body-vertical-scroll-viewport::-webkit-scrollbar-track {
          background: #f1f5f9;
          border-radius: 4px;
        }

        .ag-theme-alpine-custom .ag-body-horizontal-scroll-viewport::-webkit-scrollbar-thumb,
        .ag-theme-alpine-custom .ag-body-vertical-scroll-viewport::-webkit-scrollbar-thumb {
          background: #cbd5e1;
          border-radius: 4px;
          transition: background-color 0.2s ease;
        }

        .ag-theme-alpine-custom .ag-body-horizontal-scroll-viewport::-webkit-scrollbar-thumb:hover,
        .ag-theme-alpine-custom .ag-body-vertical-scroll-viewport::-webkit-scrollbar-thumb:hover {
          background: #94a3b8;
        }

        .ag-theme-alpine-custom .ag-overlay-loading-wrapper {
          background: rgba(255, 255, 255, 0.9);
          border-radius: 0.75rem;
        }

        .ag-theme-alpine-custom .ag-checkbox-input-wrapper {
          border-radius: 0.25rem;
        }

        .ag-theme-alpine-custom .ag-checkbox-input-wrapper.ag-checked {
          background-color: #3b82f6;
          border-color: #3b82f6;
        }
      `}</style>
    </div>
  )
}






// "use client"

// import { useEffect, useMemo, useRef, useState } from "react"
// import { AgGridReact } from "ag-grid-react"
// import { ModuleRegistry, AllCommunityModule } from 'ag-grid-community'
// import "ag-grid-community/styles/ag-grid.css"
// import "ag-grid-community/styles/ag-theme-alpine.css"
// import type { ColDef, GridReadyEvent, GridApi } from "ag-grid-community"
// import HtmlCellRenderer from "./html-cell-renderer"
// import {
//   DropdownMenu,
//   DropdownMenuTrigger,
//   DropdownMenuContent,
//   DropdownMenuCheckboxItem,
// } from "@/components/ui/dropdown-menu"
// import { Button } from "@/components/ui/button"
// import ExcelJS from 'exceljs'

// ModuleRegistry.registerModules([AllCommunityModule])

// interface DataTableProps {
//   data: any[]
//   resultType?: 'step1' | 'rule-based' | 'gat'
//   hasGroundTruthColumn?: boolean
// }

// interface ImageModalProps {
//   isOpen: boolean
//   imageSrc: string
//   onClose: () => void
// }

// function ImageModal({ isOpen, imageSrc, onClose }: ImageModalProps) {
//   if (!isOpen) return null

//   return (
//     <div
//       className="fixed inset-0 z-50 flex items-center justify-center p-4"
//       style={{ backgroundColor: 'rgba(71, 85, 105, 0.9)' }}
//       onClick={onClose}
//     >
//       <div className="relative max-w-4xl max-h-[90vh] overflow-hidden rounded-lg shadow-2xl bg-white">
//         <button
//           onClick={onClose}
//           className="absolute top-3 right-3 z-10 bg-white rounded-full p-1.5 text-red-500 hover:text-red-700 hover:bg-red-50 shadow-md transition-all"
//         >
//           <svg
//             width="20"
//             height="20"
//             viewBox="0 0 24 24"
//             fill="none"
//             xmlns="http://www.w3.org/2000/svg"
//           >
//             <path
//               d="M18 6L6 18M6 6L18 18"
//               stroke="currentColor"
//               strokeWidth="2.5"
//               strokeLinecap="round"
//               strokeLinejoin="round"
//             />
//           </svg>
//         </button>
//         <img
//           src={imageSrc}
//           alt="Enlarged view"
//           style={{
//             width: '600px',
//             height: '500px',
//             objectFit: 'contain'
//           }}
//           className="max-w-full max-h-[90vh] object-contain"
//           onClick={(e) => e.stopPropagation()}
//         />
//       </div>
//     </div>
//   )
// }

// export function DataTable({ data, resultType = 'rule-based', hasGroundTruthColumn = true }: DataTableProps) {
//   const gridRef = useRef<AgGridReact>(null)
//   const [gridApi, setGridApi] = useState<GridApi | null>(null)
//   const [columnVisibility, setColumnVisibility] = useState<Record<string, boolean>>({})
//   const [modalImage, setModalImage] = useState<string>("")
//   const [isModalOpen, setIsModalOpen] = useState(false)
//   const [isExporting, setIsExporting] = useState(false)

//   useEffect(() => {
//     console.log("DataTable received data:", data)
//   }, [data])

//   const getColumnHeaderTransformations = (type: 'step1' | 'rule-based' | 'gat'): { [key: string]: string } => {
//     if (type === 'step1') {
//       return {
//         'Name': 'Name',
//         'SMILES': 'SMILES',
//         'Ground-truth': 'Ground-truth',
//         'Nitrogen_Index': 'Nitrogen Index',
//         'Secondary_Nitrogen_Index': 'Secondary Nitrogen Index',
//         'Tertiary_Nitrogen_Index': 'Tertiary Nitrogen Index',
//         'molecule_image_base64': 'Structure',
//         'pKa_25': 'pKa at 25 °C'
//       }
//     } else if (type === 'rule-based') {
//       return {
//         'Sulfonamide': 'Sulfonamide (NH2)',
//         'Sulfonamides': 'Sulfonamide (NHR)',
//         'Secondary amines with EWG': 'Electron-deficient NH between CO/SO₂ groups',
//         'Tertiary amines with −CH2−aryl moiety': 'Benzyl group attached to tertiary amine',
//         'Tertiary amines with aromatic dialkyl moiety': 'Aromatic ring bonded to tertiary amine (N-alkyl)',
//         'Tertiary_Nitrogen_Present': 'Tertiary nitrogen',
//         'Secondary_Nitrogen_Index': 'Secondary nitrogen',
//         'pKa_25': 'pKa at 25 °C',
//         'molecule_image_base64': 'Structure',
//         'Ground-truth': 'Ground-truth',
//         '2° amine w pKa > 9.5': '2° amine w pKa > 9.5',
//         '3° amine w pKa > 9.5': '3° amine w pKa > 9.5',
//         'Score': 'Score',
//         'Likelihood': 'Likelihood'
//       }
//     } else if (type === 'gat') {
//       return {
//         'predictions': 'Is N nitrosatable?',
//         'molecule_image_base64': 'Structure',
//         'Name': 'Name',
//         'Ground-truth': 'Ground-truth'
//       }
//     }
//     return {}
//   }

//   const getColumnsToRemove = () => {
//     if (resultType === 'rule-based') {
//       return ['Tertiary amines with −CH2−aryl moiety']
//     }
//     return []
//   }

//   const transformColumnHeader = (key: string) => {
//     const transformations = getColumnHeaderTransformations(resultType)
//     const columnsToRemove = getColumnsToRemove()
    
//     if (columnsToRemove.includes(key)) {
//       return null
//     }
    
//     if (transformations[key]) {
//       return transformations[key]
//     }
    
//     const lowerKey = key.toLowerCase()
//     const matchingTransformation = Object.keys(transformations).find(
//       transformKey => transformKey.toLowerCase() === lowerKey
//     )
    
//     if (matchingTransformation) {
//       return transformations[matchingTransformation]
//     }
    
//     const defaultTransformed = key.replace(/_/g, " ").replace(/\b\w/g, (l) => l.toUpperCase())
//     return defaultTransformed
//   }

//   const processedData = useMemo(() => {
//     if (!data || !Array.isArray(data) || data.length === 0) return data
    
//     const columnsToRemove = getColumnsToRemove()
    
//     const result = data.map(row => {
//       const newRow = { ...row }
//       columnsToRemove.forEach(column => {
//         delete newRow[column]
//       })
//       return newRow
//     })
//     console.log("Processed data:", result)
//     return result
//   }, [data, resultType])

//   const findMatchingKey = (desiredKey: string, availableKeys: string[]): string | null => {
//     if (availableKeys.includes(desiredKey)) {
//       return desiredKey
//     }
    
//     const lowerDesired = desiredKey.toLowerCase()
//     const exactMatch = availableKeys.find(key => key.toLowerCase() === lowerDesired)
//     if (exactMatch) {
//       return exactMatch
//     }
    
//     const partialMatch = availableKeys.find(key => 
//       key.toLowerCase().includes(lowerDesired) || lowerDesired.includes(key.toLowerCase())
//     )
//     if (partialMatch) {
//       return partialMatch
//     }
    
//     return null
//   }

//   useEffect(() => {
//     if (processedData && processedData.length > 0) {
//       const allKeys = Object.keys(processedData[0])
      
//       console.log('Available data keys:', allKeys)
      
//       let initialVisibility: Record<string, boolean> = {}

//       if (resultType === 'step1') {
//         const defaultVisibleKeys = ['Name', 'SMILES', 'Ground-truth', 'Nitrogen_Index', 'Secondary_Nitrogen_Index', 'Tertiary_Nitrogen_Index', 'molecule_image_base64', 'pKa_25']
//         initialVisibility = allKeys.reduce((acc, key) => {
//           acc[key] = defaultVisibleKeys.some(visibleKey => 
//             key.toLowerCase() === visibleKey.toLowerCase()
//           )
//           return acc
//         }, {} as Record<string, boolean>)
//       } else if (resultType === 'rule-based') {
//         const defaultVisibleKeys = ['Name', 'Score', 'Likelihood', 'molecule_image_base64', 'Ground-truth']
//         initialVisibility = allKeys.reduce((acc, key) => {
//           acc[key] = defaultVisibleKeys.some(visibleKey => 
//             key.toLowerCase() === visibleKey.toLowerCase()
//           )
//           return acc
//         }, {} as Record<string, boolean>)
//       } else {
//         initialVisibility = allKeys.reduce((acc, key) => {
//           acc[key] = key.toLowerCase() !== 'smiles' && (key !== 'Ground-truth' || hasGroundTruthColumn)
//           return acc
//         }, {} as Record<string, boolean>)
//       }

//       setColumnVisibility(initialVisibility)
//     }
//   }, [processedData, resultType, hasGroundTruthColumn])

//   const handleImageClick = (imageSrc: string) => {
//     setModalImage(imageSrc)
//     setIsModalOpen(true)
//   }

//   const closeModal = () => {
//     setIsModalOpen(false)
//     setModalImage("")
//   }

//   const EnhancedHtmlCellRenderer = (params: any) => {
//     return (
//       <div
//         onClick={(e) => {
//           const target = e.target as HTMLElement
//           if (target.tagName === 'IMG') {
//             const img = target as HTMLImageElement
//             handleImageClick(img.src)
//           }
//         }}
//         className="cursor-pointer"
//       >
//         <HtmlCellRenderer {...params} />
//       </div>
//     )
//   }

//   const columnDefs: ColDef[] = useMemo(() => {
//     if (!processedData || processedData.length === 0) {
//       return []
//     }

//     const availableKeys = Object.keys(processedData[0])
//     console.log('Available keys for column mapping:', availableKeys)
    
//     let baseColumns: ColDef[] = []

//     if (resultType === 'step1') {
//       const step1Order = [
//         'Name', 
//         'SMILES', 
//         'Ground-truth', 
//         'Nitrogen_Index', 
//         'Secondary_Nitrogen_Index', 
//         'Tertiary_Nitrogen_Index', 
//         'molecule_image_base64', 
//         'pKa_25'
//       ]
//       if (!hasGroundTruthColumn) {
//         step1Order.filter(col => col !== 'Ground-truth')
//       }
      
//       step1Order.forEach(desiredKey => {
//         const actualKey = findMatchingKey(desiredKey, availableKeys)
//         if (actualKey) {
//           console.log(`Mapping desired key "${desiredKey}" to actual key "${actualKey}"`)
//           baseColumns.push({
//             field: actualKey,
//             sortable: true,
//             filter: true,
//             resizable: true,
//             minWidth: 100,
//             hide: !columnVisibility[actualKey],
//             headerTooltip: "Drag to resize column",
//             headerName: transformColumnHeader(actualKey) ?? actualKey,
//             cellClass: 'custom-cell',
//             headerClass: 'custom-header',
//             autoHeight: true,
//             wrapText: true,
//             valueFormatter: params => params.value || '',
//             cellStyle: { whiteSpace: 'nowrap', overflow: 'hidden', textOverflow: 'ellipsis' },
//             ...(actualKey.toLowerCase().includes('molecule_image_base64') && { cellRenderer: EnhancedHtmlCellRenderer, minWidth: 200 })
//           })
//         }
//       })
//     } else if (resultType === 'gat') {
//       let gatOrder = ['molecule_image_base64', 'Name', 'SMILES', 'Ground-truth', 'predictions']
//       if (!hasGroundTruthColumn) {
//         gatOrder = gatOrder.filter(col => col !== 'Ground-truth')
//       }
      
//       gatOrder.forEach(desiredKey => {
//         const actualKey = findMatchingKey(desiredKey, availableKeys)
//         if (actualKey) {
//           baseColumns.push({
//             field: actualKey,
//             sortable: true,
//             filter: true,
//             resizable: true,
//             minWidth: 100,
//             hide: !columnVisibility[actualKey],
//             headerTooltip: "Drag to resize column",
//             headerName: transformColumnHeader(actualKey) ?? actualKey,
//             cellClass: 'custom-cell',
//             headerClass: 'custom-header',
//             autoHeight: true,
//             wrapText: true,
//             valueFormatter: params => params.value || '',
//             cellStyle: { whiteSpace: 'nowrap', overflow: 'hidden', textOverflow: 'ellipsis' },
//             ...(actualKey.toLowerCase().includes('base64') && { cellRenderer: EnhancedHtmlCellRenderer, minWidth: 200 }),
//             ...(actualKey.toLowerCase().includes('predictions') && { cellRenderer: EnhancedHtmlCellRenderer, minWidth: 200 })
//           })
//         }
//       })
//     } else {
//       const ruleBasedOrder = ['Name', 'Score', 'Ground-truth', 'Likelihood', 'molecule_image_base64']
//       if (!hasGroundTruthColumn) {
//         ruleBasedOrder.filter(col => col !== 'Ground-truth')
//       }
      
//       ruleBasedOrder.forEach(desiredKey => {
//         const actualKey = findMatchingKey(desiredKey, availableKeys)
//         if (actualKey) {
//           console.log(`Mapping desired key "${desiredKey}" to actual key "${actualKey}"`)
//           baseColumns.push({
//             field: actualKey,
//             sortable: true,
//             filter: true,
//             resizable: true,
//             minWidth: 100,
//             hide: !columnVisibility[actualKey],
//             headerTooltip: "Drag to resize column",
//             headerName: transformColumnHeader(actualKey) ?? actualKey,
//             cellClass: 'custom-cell',
//             headerClass: 'custom-header',
//             autoHeight: true,
//             wrapText: true,
//             valueFormatter: params => {
//               if (params.value === 0) return "0.0"
//               if (params.value === null || params.value === undefined || params.value === "") return ""
//               return String(params.value)
//             },
//             cellStyle: { whiteSpace: 'nowrap', overflow: 'hidden', textOverflow: 'ellipsis' },
//             ...(actualKey.toLowerCase().includes('base64') && { cellRenderer: EnhancedHtmlCellRenderer, minWidth: 200 })
//           })
//         }
//       })
//     }

//     const processedKeys = baseColumns.map(col => col.field)
//     const remainingKeys = availableKeys.filter(key => !processedKeys.includes(key))
    
//     console.log('Adding remaining keys:', remainingKeys)
    
//     remainingKeys.forEach(key => {
//       const transformedHeader = transformColumnHeader(key)
//       if (transformedHeader === null) return

//       console.log(`Adding remaining column: ${key} with header: ${transformedHeader}`)
      
//       baseColumns.push({
//         field: key,
//         sortable: true,
//         filter: true,
//         resizable: true,
//         minWidth: 100,
//         hide: !columnVisibility[key],
//         headerTooltip: "Drag to resize column",
//         headerName: transformedHeader,
//         cellClass: 'custom-cell',
//         headerClass: 'custom-header',
//         autoHeight: true,
//         wrapText: true,
//         valueFormatter: params => {
//           if (params.value === 0) return "0.0"
//           if (params.value === null || params.value === undefined || params.value === "") return ""
//           return String(params.value)
//         },
//         cellStyle: { whiteSpace: 'nowrap', overflow: 'hidden', textOverflow: 'ellipsis' },
//         ...(key.toLowerCase().includes('structure') ? { cellRenderer: EnhancedHtmlCellRenderer, minWidth: 200 } : {}),
//         ...(key.toLowerCase().includes('base64_svg') ? { cellRenderer: EnhancedHtmlCellRenderer, minWidth: 200 } : {}),
//         ...(key.toLowerCase().includes('molecule_image_base64') ? { cellRenderer: EnhancedHtmlCellRenderer, minWidth: 200 } : {}),
//         ...(key.toLowerCase().includes("nitrostable") ? { cellRenderer: EnhancedHtmlCellRenderer, minWidth: 200 } : {})
//       })
//     })

//     console.log('Final column definitions:', baseColumns.map(col => ({ field: col.field, headerName: col.headerName })))
    
//     return baseColumns
//   }, [processedData, columnVisibility, resultType, hasGroundTruthColumn])

//   const defaultColDef: ColDef = {
//     flex: 1,
//     sortable: true,
//     filter: true,
//     resizable: true,
//     floatingFilter: true,
//     suppressAutoSize: true,
//     cellClass: 'custom-cell',
//     wrapText: true
//   }

//   const onGridReady = (params: GridReadyEvent) => {
//     setGridApi(params.api)
//     params.api.sizeColumnsToFit()
//   }

//   const base64ToBuffer = (base64: string): ArrayBuffer => {
//     const base64Data = base64.includes(',') ? base64.split(',')[1] : base64
//     const binaryString = atob(base64Data)
//     const bytes = new Uint8Array(binaryString.length)
//     for (let i = 0; i < binaryString.length; i++) {
//       bytes[i] = binaryString.charCodeAt(i)
//     }
//     return bytes.buffer
//   }

//   const exportToExcel = async () => {
//     if (!gridApi || !processedData || processedData.length === 0) {
//       console.log("No data to export")
//       return
//     }

//     setIsExporting(true)

//     try {
//       const workbook = new ExcelJS.Workbook()
//       const worksheet = workbook.addWorksheet('Results')

//       const visibleColumns = columnDefs.filter(col => !col.hide && col.field)
//       console.log('Visible columns:', visibleColumns.map(c => c.headerName))

//       const headerRow = worksheet.addRow(visibleColumns.map(col => col.headerName || col.field || ''))
//       headerRow.font = { bold: true, size: 12 }
//       headerRow.fill = { type: 'pattern', pattern: 'solid', fgColor: { argb: 'FFE0E7EF' } }
//       headerRow.eachCell((cell) => {
//         cell.border = { top: { style: 'thin' }, left: { style: 'thin' }, bottom: { style: 'thin' }, right: { style: 'thin' } }
//       })

//       const imageColumnIndices: number[] = []
//       const textWithLineBreaksColumnIndices: number[] = []
//       visibleColumns.forEach((col, index) => {
//         const field = col.field?.toLowerCase() || ''
//         if (field.includes('structure') || field.includes('base64') || field.includes('image')) {
//           imageColumnIndices.push(index)
//           console.log(`Image column found: ${col.headerName} at index ${index}`)
//         } else if (field.includes('predictions')) {
//           textWithLineBreaksColumnIndices.push(index)
//           console.log(`Text with line breaks column found: ${col.headerName} at index ${index}`)
//         }
//       })
//       console.log('Detected image columns:', imageColumnIndices)
//       console.log('Detected text with line breaks columns:', textWithLineBreaksColumnIndices)

//       for (let rowIndex = 0; rowIndex < processedData.length; rowIndex++) {
//         const rowData = processedData[rowIndex]
//         const excelRowNumber = rowIndex + 2 // Row 2 for first data row

//         const excelRow = worksheet.addRow(
//           visibleColumns.map((col, colIndex) => {
//             const field = col.field || ''
//             let value = rowData[field]

//             if (textWithLineBreaksColumnIndices.includes(colIndex)) {
//               return value !== null && value !== undefined ? String(value).replace(/<br>/g, '\n') : ''
//             } else if (imageColumnIndices.includes(colIndex)) {
//               return ''
//             }
//             return value !== null && value !== undefined ? String(value) : ''
//           })
//         )

//         excelRow.height = 250
//         excelRow.eachCell((cell, colNumber) => {
//           cell.border = { top: { style: 'thin' }, left: { style: 'thin' }, bottom: { style: 'thin' }, right: { style: 'thin' } }
//           if (!imageColumnIndices.includes(colNumber - 1)) {
//             cell.alignment = { horizontal: 'center', vertical: 'middle' }
//           }
//         })

//         for (const colIndex of imageColumnIndices) {
//           const field = visibleColumns[colIndex].field || ''
//           const base64Data = rowData[field]

//           if (
//             base64Data &&
//             typeof base64Data === 'string' &&
//             (base64Data.startsWith('data:image') || base64Data.startsWith('iVBOR'))
//           ) {
//             const processedBase64 = base64Data.startsWith('data:image')
//               ? (base64Data.includes(',') ? base64Data.split(',')[1] : base64Data)
//               : base64Data

//             try {
//               const imageBuffer = base64ToBuffer(processedBase64)
//               let extension = base64Data.match(/data:image\/(\w+);/)?.[1] || 'png'
//               if (extension === 'jpg') extension = 'jpeg'
//               const imageId = workbook.addImage({
//                 buffer: imageBuffer,
//                 extension: extension as 'png' | 'jpeg' | 'gif'
//               })

//               const imageWidth = 260
//               const imageHeight = 260
//               const colWidth = 48

//               worksheet.getColumn(colIndex + 1).width = colWidth

//               worksheet.addImage(imageId, {
//                 tl: { col: colIndex + 0.15, row: excelRowNumber - 0.8 },
//                 ext: { width: imageWidth, height: imageHeight }
//               })

//               console.log(`✅ Added large image at Row ${excelRowNumber}, Col ${colIndex + 1}`)
//             } catch (err) {
//               console.error(`❌ Image error Row ${excelRowNumber}, Col ${colIndex}:`, err)
//             }
//           }
//         }
//       }

//       visibleColumns.forEach((col, index) => {
//         if (!imageColumnIndices.includes(index)) {
//           const column = worksheet.getColumn(index + 1)
//           let maxLength = (col.headerName?.length || 10)
//           processedData.forEach(row => {
//             const cellValue = row[col.field || '']
//             if (cellValue) maxLength = Math.max(maxLength, String(cellValue).length)
//           })
//           column.width = Math.min(maxLength + 2, 50)
//         }
//       })

//       worksheet.views = [{ state: 'frozen', xSplit: 0, ySplit: 1 }]

//       const buffer = await workbook.xlsx.writeBuffer()
//       const blob = new Blob([buffer], { type: 'application/vnd.openxmlformats-officedocument.spreadsheetml.sheet' })
//       const fileName = resultType === 'step1' ? "chemical-visualization-results.xlsx" : resultType === 'rule-based' ? "chemical-analysis-results-rule-based.xlsx" : "chemical-analysis-results.xlsx"
//       const url = URL.createObjectURL(blob)
//       const a = document.createElement('a')
//       a.href = url
//       a.download = fileName
//       document.body.appendChild(a)
//       a.click()
//       document.body.removeChild(a)
//       URL.revokeObjectURL(url)

//       console.log("✅ Excel export completed successfully!")
//     } catch (error) {
//       console.error("❌ Error exporting to Excel:", error)
//     } finally {
//       setIsExporting(false)
//     }
//   }

//   const toggleColumnVisibility = (field: string) => {
//     setColumnVisibility(prev => ({ ...prev, [field]: !prev[field] }))
//   }

//   if (!processedData || !Array.isArray(processedData) || processedData.length === 0) {
//     return (
//       <div className="text-center py-8 text-gray-500">
//         <div>No data to display</div>
//       </div>
//     )
//   }

//   return (
//     <div className="space-y-4">
//       <div className="flex justify-between items-center mb-2">
//         <div className="text-sm text-gray-600">
//           Displaying results for {processedData.length} molecules
//           {resultType === 'step1' && (
//             <span className="ml-2 px-2 py-1 bg-blue-100 text-blue-800 rounded-md text-xs">
//               Step 1: Visualization
//             </span>
//           )}
//           {resultType === 'rule-based' && (
//             <span className="ml-2 px-2 py-1 bg-blue-100 text-blue-800 rounded-md text-xs">
//               Knowledge-based Model
//             </span>
//           )}
//           {resultType === 'gat' && (
//             <span className="ml-2 px-2 py-1 bg-green-100 text-green-800 rounded-md text-xs">
//               GAT Model
//             </span>
//           )}
//         </div>
//         <div className="flex items-center gap-2">
//           <DropdownMenu>
//             <DropdownMenuTrigger asChild>
//               <Button variant="outline" className="px-3 py-1 text-sm">
//                 Select Columns
//               </Button>
//             </DropdownMenuTrigger>
//             <DropdownMenuContent className="max-h-96 overflow-y-auto">
//               {Object.keys(columnVisibility).map((field) => {
//                 const displayName = transformColumnHeader(field)
//                 if (displayName === null) return null
                
//                 return (
//                   <DropdownMenuCheckboxItem
//                     key={field}
//                     checked={columnVisibility[field]}
//                     onCheckedChange={() => toggleColumnVisibility(field)}
//                     onSelect={(e) => e.preventDefault()}
//                   >
//                     {displayName}
//                   </DropdownMenuCheckboxItem>
//                 )
//               })}
//             </DropdownMenuContent>
//           </DropdownMenu>
//           <Button
//             onClick={exportToExcel}
//             variant="outline"
//             className="px-3 py-1 text-sm"
//             disabled={isExporting}
//           >
//             {isExporting ? (
//               <>
//                 <div className="animate-spin rounded-full h-4 w-4 border-b-2 border-gray-600 mr-2" />
//                 Exporting...
//               </>
//             ) : (
//               'Export to Excel'
//             )}
//           </Button>
//         </div>
//       </div>
//       <div className="ag-theme-alpine-custom w-full h-[600px] border rounded-xl shadow-lg overflow-hidden">
//         <AgGridReact
//           ref={gridRef}
//           rowData={processedData}
//           columnDefs={columnDefs}
//           defaultColDef={defaultColDef}
//           pagination={true}
//           paginationPageSize={50}
//           suppressCellFocus={true}
//           enableCellTextSelection={true}
//           onGridReady={onGridReady}
//           domLayout="normal"
//           animateRows={true}
//           rowSelection="multiple"
//           headerHeight={48}
//           suppressMovableColumns={true}
//           onFirstDataRendered={(params) => {
//             params.api.sizeColumnsToFit()
//           }}
//         />
//       </div>

//       <ImageModal
//         isOpen={isModalOpen}
//         imageSrc={modalImage}
//         onClose={closeModal}
//       />

//       <style jsx global>{`
//         .ag-theme-alpine-custom {
//           --ag-foreground-color: #1f2937;
//           --ag-background-color: #ffffff;
//           --ag-header-background-color: #f8fafc;
//           --ag-header-foreground-color: #1e293b;
//           --ag-row-hover-background-color: #f0f9ff;
//           --ag-selected-row-background-color: #dbeafe;
//           --ag-border-color: #e2e8f0;
//           --ag-header-height: 48px;
//           --ag-row-height: 200px;
//           --ag-font-size: 14px;
//           --ag-font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, Oxygen, Ubuntu, Cantarell, 'Open Sans', 'Helvetica Neue', sans-serif;
//           --ag-cell-horizontal-padding: 16px;
//           --ag-grid-size: 8px;
//           --ag-row-border-color: #f1f5f9;
//         }

//         .ag-theme-alpine-custom .ag-header-cell {
//           background: linear-gradient(135deg, #f8fafc 0%, #f1f5f9 100%);
//           border-bottom: 2px solid #e2e8f0;
//           font-weight: 600;
//           color: #1e293b;
//           padding: 0 16px;
//           display: flex;
//           align-items: center;
//         }

//         .ag-theme-alpine-custom .ag-header-cell:hover {
//           background: linear-gradient(135deg, #f1f5f9 0%, #e2e8f0 100%);
//         }

//         .ag-theme-alpine-custom .custom-header {
//           border-right: 1px solid #e2e8f0;
//         }

//         .ag-theme-alpine-custom .ag-cell {
//           padding: 8px 16px;
//           line-height: 26px;
//           border-bottom: 1px solid #f1f5f9;
//           border-right: 1px solid #f8fafc;
//           display: flex;
//           align-items: center;
//         }

//         .ag-theme-alpine-custom .custom-cell {
//           transition: all 0.2s ease;
//         }

//         .ag-theme-alpine-custom .ag-row {
//           transition: all 0.2s ease;
//         }

//         .ag-theme-alpine-custom .ag-row:hover {
//           background-color: #f0f9ff;
//           box-shadow: 0 1px 3px rgba(59, 130, 246, 0.1);
//         }

//         .ag-theme-alpine-custom .ag-row-selected {
//           background-color: #dbeafe !important;
//           border-left: 3px solid #3b82f6;
//         }

//         .ag-theme-alpine-custom .ag-paging-panel {
//           padding: 32px 32px 32px 32px;
//           background: linear-gradient(90deg, #f0f9ff 0%, #e0e7ef 100%);
//           border-top: 2px solid #e2e8f0;
//           border-radius: 0 0 1rem 1rem;
//           box-shadow: 0 -2px 8px 0 rgba(59,130,246,0.04);
//           display: flex;
//           align-items: center;
//           justify-content: center;
//           gap: 16px;
//         }

//         .ag-theme-alpine-custom .ag-paging-button {
//           color: #2563eb;
//           background: #f8fafc;
//           border-radius: 9999px;
//           padding: 0.75rem 1.25rem;
//           margin: 0 6px;
//           font-weight: 700;
//           font-size: 1.15rem;
//           box-shadow: 0 2px 8px rgba(59,130,246,0.08);
//           border: 2px solid #e0e7ef;
//           transition: all 0.18s cubic-bezier(.4,0,.2,1);
//           outline: none;
//           display: flex;
//           align-items: center;
//           gap: 0.5rem;
//         }

//         .ag-theme-alpine-custom .ag-paging-button svg {
//           width: 1.25em;
//           height: 1.25em;
//           stroke-width: 2.5;
//           color: #2563eb;
//           transition: color 0.2s;
//         }

//         .ag-theme-alpine-custom .ag-paging-button:hover:not(.ag-disabled),
//         .ag-theme-alpine-custom .ag-paging-button:focus:not(.ag-disabled) {
//           background: #dbeafe;
//           color: #1d4ed8;
//           border-color: #93c5fd;
//           box-shadow: 0 4px 16px 0 rgba(59,130,246,0.13);
//           transform: translateY(-2px) scale(1.06);
//         }

//         .ag-theme-alpine-custom .ag-paging-button:hover:not(.ag-disabled) svg,
//         .ag-theme-alpine-custom .ag-paging-button:focus:not(.ag-disabled) svg {
//           color: #1d4ed8;
//         }

//         .ag-theme-alpine-custom .ag-paging-button.ag-disabled {
//           opacity: 0.5;
//           cursor: not-allowed;
//           background: #f1f5f9;
//           color: #94a3b8;
//           border-color: #e0e7ef;
//           box-shadow: none;
//         }

//         .ag-theme-alpine-custom .ag-paging-number {
//           color: #1e293b;
//           font-weight: 700;
//           font-size: 1.1rem;
//           margin: 0 10px;
//           background: #e0e7ef;
//           border-radius: 0.5rem;
//           padding: 10px 18px;
//           box-shadow: 0 1px 2px rgba(59,130,246,0.04);
//           transition: background 0.2s, color 0.2s;
//         }

//         .ag-theme-alpine-custom .ag-paging-number.ag-paging-number-current {
//           background: #2563eb;
//           color: #fff;
//           box-shadow: 0 2px 8px 0 rgba(59,130,246,0.12);
//           border: 2px solid #2563eb;
//           transform: scale(1.10);
//         }

//         .ag-theme-alpine-custom .ag-floating-filter {
//           padding: 4px 8px;
//           border: 1px solid #e2e8f0;
//           border-radius: 4px;
//           background-color: #ffffff;
//           box-shadow: 0 1px 2px rgba(0, 0, 0, 0.05);
//           transition: all 0.2s ease;
//         }

//         .ag-theme-alpine-custom .ag-floating-filter:focus-within {
//           border-color: #3b82f6;
//           box-shadow: 0 0 0 2px rgba(59, 130, 246, 0.2);
//         }

//         .ag-theme-alpine-custom .ag-floating-filter-input {
//           font-size: 14px;
//           color: #1f2937;
//           outline: none;
//           padding: 2px 6px;
//           width: 100%;
//         }

//         .ag-theme-alpine-custom .ag-floating-filter-button {
//           background: #f8fafc;
//           border: 1px solid #e2e8f0;
//           border-radius: 4px;
//           padding: 2px 6px;
//           color: #1e293b;
//           transition: all 0.2s ease;
//         }

//         .ag-theme-alpine-custom .ag-floating-filter-button:hover {
//           background: #f0f9ff;
//           border-color: #93c5fd;
//           color: #2563eb;
//         }

//         .ag-theme-alpine-custom .ag-pinned-left-header,
//         .ag-theme-alpine-custom .ag-pinned-left-cols-container {
//           border-right: 2px solid #e2e8f0;
//           box-shadow: 2px 0 4px rgba(0, 0, 0, 0.05);
//         }

//         .ag-theme-alpine-custom .ag-pinned-left-header {
//           background: linear-gradient(135deg, #fafbfc 0%, #f3f4f6 100%);
//         }

//         .ag-theme-alpine-custom .ag-body-horizontal-scroll-viewport::-webkit-scrollbar,
//         .ag-theme-alpine-custom .ag-body-vertical-scroll-viewport::-webkit-scrollbar {
//           width: 8px;
//           height: 8px;
//         }

//         .ag-theme-alpine-custom .ag-body-horizontal-scroll-viewport::-webkit-scrollbar-track,
//         .ag-theme-alpine-custom .ag-body-vertical-scroll-viewport::-webkit-scrollbar-track {
//           background: #f1f5f9;
//           border-radius: 4px;
//         }

//         .ag-theme-alpine-custom .ag-body-horizontal-scroll-viewport::-webkit-scrollbar-thumb,
//         .ag-theme-alpine-custom .ag-body-vertical-scroll-viewport::-webkit-scrollbar-thumb {
//           background: #cbd5e1;
//           border-radius: 4px;
//           transition: background-color 0.2s ease;
//         }

//         .ag-theme-alpine-custom .ag-body-horizontal-scroll-viewport::-webkit-scrollbar-thumb:hover,
//         .ag-theme-alpine-custom .ag-body-vertical-scroll-viewport::-webkit-scrollbar-thumb:hover {
//           background: #94a3b8;
//         }

//         .ag-theme-alpine-custom .ag-overlay-loading-wrapper {
//           background: rgba(255, 255, 255, 0.9);
//           border-radius: 0.75rem;
//         }

//         .ag-theme-alpine-custom .ag-checkbox-input-wrapper {
//           border-radius: 0.25rem;
//         }

//         .ag-theme-alpine-custom .ag-checkbox-input-wrapper.ag-checked {
//           background-color: #3b82f6;
//           border-color: #3b82f6;
//         }
//         `}</style>
//       </div>
//     )
//   }
