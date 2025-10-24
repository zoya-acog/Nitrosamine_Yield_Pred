import { type NextRequest, NextResponse } from "next/server"
import { exec } from "child_process"
import { writeFile, readFile, unlink, mkdir } from "fs/promises"
import { join } from "path"

export async function POST(request: NextRequest) {
  try {
    const formData = await request.formData()
    const file = formData.get("file") as File

    if (!file) {
      return NextResponse.json({ error: "File is required" }, { status: 400 })
    }

    const projectRoot = "/app"
    const outputDir = join(projectRoot, "output")
    await mkdir(outputDir, { recursive: true })
    const tempFilePath = join(outputDir, file.name)

    const fileBuffer = Buffer.from(await file.arrayBuffer())
    await writeFile(tempFilePath, fileBuffer)

    // Parse input CSV to extract Ground Truth column (if present)
    let groundTruthMap = new Map<string, string>()
    let hasGroundTruthColumn = false
    const fileText = await readFile(tempFilePath, "utf-8")
    const inputLines = fileText.trim().split('\n')
    if (inputLines.length > 0) {
      const header = parseCSVLine(inputLines[0])
      const smilesIndex = header.indexOf('SMILES')
      const groundTruthIndex = header.indexOf('Ground-truth')
      if (smilesIndex !== -1 && groundTruthIndex !== -1) {
        hasGroundTruthColumn = true
        for (let i = 1; i < inputLines.length; i++) {
          const row = parseCSVLine(inputLines[i])
          const smile = row[smilesIndex]?.trim()
          const groundTruth = row[groundTruthIndex]?.trim()
          if (smile && groundTruth) {
            groundTruthMap.set(smile, groundTruth)
          }
        }
        console.log("Input CSV groundTruthMap:", Array.from(groundTruthMap.entries()))
      }
    }

    const outputFilePath = join(outputDir, "step1_output.csv")
    const pythonBin = "/app/venv/bin/python"
    const command = `${pythonBin} ${join(projectRoot, "cli.py")} rule-step1 -i ${tempFilePath} -o ${outputDir}`

    console.log(`Executing command: ${command}`)
    await new Promise<void>((resolve, reject) => {
      exec(command, { cwd: projectRoot }, (error, stdout, stderr) => {
        if (error) {
          console.error(`exec error: ${error}`)
          console.error(`Script stdout: ${stdout}`)
          console.error(`Script stderr: ${stderr}`)
          unlink(tempFilePath).catch(console.error)
          reject(new Error(`Step 1 script execution failed: ${stderr}`))
          return
        }
        console.log(`Script stdout: ${stdout}`)
        console.error(`Script stderr: ${stderr}`)
        resolve()
      })
    })

    const resultCsv = await readFile(outputFilePath, "utf-8")
    console.log(`Raw Output CSV for Step 1:\n`, resultCsv)

    await unlink(tempFilePath)
    await unlink(outputFilePath)

    let data = parseCsv(resultCsv)
    console.log("Data after parseCsv (before GT merge):")
    if (data.length > 0) {
      console.log(data[0])
    }

    // Merge Ground Truth if present
    if (hasGroundTruthColumn && groundTruthMap.size > 0) {
      console.log("Merging Ground-truth for Step 1 output")
      data = data.map(row => {
        const smiles = row.SMILES?.trim()
        const groundTruth = groundTruthMap.get(smiles) || row['Ground-truth'] || ''
        console.log(`Processing row: SMILES: '${smiles}', Ground-truth: '${groundTruth}'`)
        return {
          ...row,
          'Ground-truth': groundTruth
        }
      })
    } else if (!hasGroundTruthColumn) {
      data = data.map(row => {
        const newRow = { ...row }
        delete newRow['Ground-truth']
        return newRow
      })
    }

    console.log(`Parsed ${data.length} rows from CSV`)
    console.log("Sample row:", data[0])

    return NextResponse.json({ success: true, data, hasGroundTruthColumn })
  } catch (error: any) {
    console.error("Processing error:", error)
    return NextResponse.json({ error: error.message || "Internal server error" }, { status: 500 })
  }
}

function parseCsv(csvText: string): Record<string, string>[] {
  const lines = csvText.trim().split('\n')
  if (lines.length === 0) return []

  const headers = parseCSVLine(lines[0])
  const data: Record<string, string>[] = []

  for (let i = 1; i < lines.length; i++) {
    const values = parseCSVLine(lines[i])
    const row: Record<string, string> = {}
    headers.forEach((header, index) => {
      row[header] = values[index] ?? ""
    })
    data.push(row)
  }

  return data
}

function parseCSVLine(line: string): string[] {
  const result: string[] = []
  let current = ''
  let inQuotes = false
  let i = 0

  while (i < line.length) {
    const char = line[i]
    if (char === '"') {
      if (inQuotes && line[i + 1] === '"') {
        current += '"'
        i += 2
      } else {
        inQuotes = !inQuotes
        i++
      }
    } else if (char === ',' && !inQuotes) {
      result.push(current.trim())
      current = ''
      i++
    } else {
      current += char
      i++
    }
  }
  result.push(current.trim())
  return result
}