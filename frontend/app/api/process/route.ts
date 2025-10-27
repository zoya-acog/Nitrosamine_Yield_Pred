
import { type NextRequest, NextResponse } from "next/server"
import { exec } from "child_process"
import { writeFile, readFile, unlink, mkdir } from "fs/promises"
import { join } from "path"

export async function POST(request: NextRequest) {
  try {
    const formData = await request.formData()
    const file = formData.get("file") as File
    const model = formData.get("model") as string

    console.log("=== API PROCESS DEBUG ===")
    console.log("FormData entries:")
    for (const [key, value] of formData.entries()) {
      console.log(`  ${key}:`, value instanceof File ? `File(${value.name}, ${value.size} bytes)` : value)
    }
    console.log("File:", file ? `File(${file.name}, ${file.size} bytes)` : "null")
    console.log("Model:", model)

    if (!file || !model) {
      console.log("ERROR: Missing file or model parameter")
      return NextResponse.json({ error: "File and model are required" }, { status: 400 })
    }

    const projectRoot = "/app"
    const outputDir = join(projectRoot, "output")
    await mkdir(outputDir, { recursive: true })
    const tempFilePath = join(outputDir, file.name)

    console.log("Writing file to:", tempFilePath)
    const fileBuffer = Buffer.from(await file.arrayBuffer())
    await writeFile(tempFilePath, fileBuffer)

    // Parse input CSV to extract Ground Truth column and debug content
    let groundTruthMap = new Map<string, string>()
    let hasGroundTruthColumn = false;
    const fileText = await readFile(tempFilePath, "utf-8")
    console.log("Input CSV content:")
    console.log(fileText)

    const inputLines = fileText.trim().split('\n')
    console.log("Input CSV lines:", inputLines.length)
    if (inputLines.length > 0) {
      const header = parseCSVLine(inputLines[0])
      console.log("CSV Header:", header)
      const smilesIndex = header.indexOf('SMILES')
      const groundTruthIndex = header.indexOf('Ground Truth')
      console.log("SMILES index:", smilesIndex, "Ground Truth index:", groundTruthIndex)
      if (smilesIndex !== -1 && groundTruthIndex !== -1) {
        hasGroundTruthColumn = true;
        for (let i = 1; i < inputLines.length; i++) {
          const row = parseCSVLine(inputLines[i])
          const smile = row[smilesIndex]?.trim()
          const groundTruth = row[groundTruthIndex]?.trim()
          if (smile && groundTruth) {
            groundTruthMap.set(smile, groundTruth)
          }
        }
      }
      console.log("Input CSV groundTruthMap:", Array.from(groundTruthMap.entries()))
    }

    let command: string
    let outputFilePath: string
    const pythonBin = "/app/venv/bin/python"

    // Check if this is step 3 (contains pKa values) by looking at the CSV content
    const isStep3 = fileText.includes('pKa_25') && !fileText.includes('Nitrogen_Index')
    console.log("Is Step 3 (with pKa):", isStep3)

    if (model === "rule-based") {
      if (isStep3) {
        // Step 3: Process with pKa values
        outputFilePath = join(outputDir, "final_score.csv")
        command = `${pythonBin} ${join(projectRoot, "cli.py")} rule-step3 -i ${tempFilePath} -o ${outputDir} --visualize`
      } else {
        // This should not happen for /api/process - step 1 goes to /api/visualize
        outputFilePath = join(outputDir, "rule_based_predictions.csv")
        command = `${pythonBin} ${join(projectRoot, "cli.py")} rule -i ${tempFilePath} -o ${outputDir} --visualize`
      }
    } else if (model === "gat") {
      outputFilePath = join(outputDir, "gat_predictions.csv")
      command = `${pythonBin} ${join(projectRoot, "cli.py")} gat -i ${tempFilePath} -m ${join(projectRoot, "os_duplicate_model.pt")} -o ${outputDir}`
    } else {
      await unlink(tempFilePath).catch(console.error)
      return NextResponse.json({ error: "Invalid model selected" }, { status: 400 })
    }

    console.log(`=== EXECUTING PYTHON SCRIPT ===`)
    console.log(`Command: ${command}`)
    console.log(`Working directory: ${projectRoot}`)
    console.log(`Input file exists: ${tempFilePath}`)

    await new Promise<void>((resolve, reject) => {
      exec(command, { cwd: projectRoot }, (error, stdout, stderr) => {
        console.log(`=== SCRIPT EXECUTION RESULTS ===`)
        console.log(`Exit code: ${error?.code || 'success'}`)
        console.log(`Script stdout: ${stdout}`)
        console.log(`Script stderr: ${stderr}`)

        if (error) {
          console.error(`=== SCRIPT EXECUTION FAILED ===`)
          console.error(`Error message: ${error.message}`)
          console.error(`Error code: ${error.code}`)
          unlink(tempFilePath).catch(console.error)
          reject(new Error(`Script execution failed (code ${error.code}): ${stderr || stdout}`))
          return
        }

        console.log(`=== SCRIPT EXECUTION SUCCEEDED ===`)
        resolve()
      })
    })

    const resultCsv = await readFile(outputFilePath, "utf-8")
    console.log(`Raw Output CSV for model ${model}:\n`, resultCsv)

    await unlink(tempFilePath)
    await unlink(outputFilePath)

    let data = parseCsv(resultCsv)
    console.log("Data after parseCsv (before GT merge):");
    if (data.length > 0) {
      console.log(data[0]);
    }

    // Merge Ground Truth for GAT model
    if (model === "gat" && groundTruthMap.size > 0) {
      console.log("Attempting to merge Ground Truth for GAT model.");
      console.log("Ground Truth Map (from input CSV):");
      groundTruthMap.forEach((value, key) => console.log(`  SMILES: ${key}, Ground Truth: ${value}`));

      data = data.map(row => {
        const smiles = row.SMILES?.trim()
        const groundTruthFromMap = groundTruthMap.get(smiles);
        const groundTruth = groundTruthFromMap || row['Ground Truth'] || ''
        console.log(`  Processing row: SMILES from GAT output: '${smiles}', Ground Truth from map: '${groundTruthFromMap}', Final Ground Truth: '${groundTruth}'`);
        return {
          ...row,
          'Ground Truth': groundTruth
        }
      })
    } else if (model === "gat" && !hasGroundTruthColumn) {
      // Remove Ground Truth column if it doesn't exist in the input CSV
      data = data.map(row => {
        const newRow = { ...row };
        delete newRow['Ground Truth'];
        return newRow;
      });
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