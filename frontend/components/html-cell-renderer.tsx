
// "use client";

// import { ICellRendererParams } from 'ag-grid-community';

// const HtmlCellRenderer = (params: ICellRendererParams) => {
//   const { value, colDef } = params;
//   console.log(`HtmlCellRenderer for ${colDef?.field}: ${value?.slice(0, 50)}...`);

//   // Handle image columns
//   if (
//     value &&
//     typeof value === 'string' &&
//     value.length > 100 &&
//     (
//       colDef?.field?.toLowerCase() === 'structure' ||
//       colDef?.field?.toLowerCase() === 'base64_svg' ||
//       colDef?.field?.toLowerCase() === 'molecule_image_base64' // Add this
//     )
//   ) {
//     try {
//       // Clean the value (remove quotes or extra whitespace)
//       let cleanedValue = value.trim().replace(/^"|"$/g, '');

//       // Validate base64
//       atob(cleanedValue);

//       // Assume PNG for molecule_image_base64 (since it starts with iVBOR...)
//       let imgSrc = `data:image/png;base64,${cleanedValue}`;

//       // Check if it’s an SVG based on the base64 prefix
//       if (cleanedValue.startsWith('PD94bWwg')) {
//         imgSrc = `data:image/svg+xml;base64,${cleanedValue}`;
//       }

//       return (
//         <div style={{ display: 'flex', justifyContent: 'center', alignItems: 'center', height: '100%' }}>
//           <img
//             src={imgSrc}
//             alt="Molecule Structure"
//             style={{ maxHeight: '70px', maxWidth: '60%', objectFit: 'contain', margin: 'auto' }}
//             onError={(e) => {
//               console.error(`Failed to load image for ${colDef?.field}: ${e}`);
//               // Update the element to show an error message
//               e.currentTarget.style.display = 'none';
//               e.currentTarget.parentElement!.innerHTML = '<div>Failed to load image</div>';
//             }}
//           />
//         </div>
//       );
//     } catch (e) {
//       console.error(`Invalid base64 for ${colDef?.field}: ${e}`);
//       return <div>Invalid image data</div>;
//     }
//   }

//   // For non-image columns, render the value as text (avoid dangerouslySetInnerHTML for safety)
//   return <div>{value || ''}</div>;
// };

// export default HtmlCellRenderer;





"use client";

import { ICellRendererParams } from 'ag-grid-community';

const HtmlCellRenderer = (params: ICellRendererParams) => {
  const { value, colDef } = params;
  console.log(`HtmlCellRenderer for ${colDef?.field}: ${value?.slice(0, 50)}...`);

  // Handle image columns
  if (
    value &&
    typeof value === 'string' &&
    value.length > 100 &&
    (
      colDef?.field?.toLowerCase() === 'structure' ||
      colDef?.field?.toLowerCase() === 'base64_svg' ||
      colDef?.field?.toLowerCase() === 'molecule_image_base64'
    )
  ) {
    try {
      // Clean the value (remove quotes or extra whitespace)
      let cleanedValue = value.trim().replace(/^"|"$/g, '');

      // Validate base64
      atob(cleanedValue);

      // Assume PNG for molecule_image_base64 (since it starts with iVBOR...)
      let imgSrc = `data:image/png;base64,${cleanedValue}`;

      // Check if it’s an SVG based on the base64 prefix
      if (cleanedValue.startsWith('PD94bWwg')) {
        imgSrc = `data:image/svg+xml;base64,${cleanedValue}`;
      }

      return (
        <div style={{ display: 'flex', justifyContent: 'center', alignItems: 'center', height: '100%' }}>
          <img
            src={imgSrc}
            alt="Molecule Structure"
            style={{ maxHeight: '200px', maxWidth: '100%', objectFit: 'contain', margin: 'auto' }}
            onError={(e) => {
              console.error(`Failed to load image for ${colDef?.field}: ${e}`);
              e.currentTarget.style.display = 'none';
              e.currentTarget.parentElement!.innerHTML = '<div>Failed to load image</div>';
            }}
          />
        </div>
      );
    } catch (e) {
      console.error(`Invalid base64 for ${colDef?.field}: ${e}`);
      return <div>Invalid image data</div>;
    }
  }

  // Detect HTML content (e.g., contains <br>, <p>, <div>, etc.)
  if (typeof value === 'string' && value.match(/<[a-z][\s\S]*>/i)) {
    return <div dangerouslySetInnerHTML={{ __html: value }} />;
  }

  // For non-HTML, non-image columns, render the value as plain text
  return <div>{value || ''}</div>;
};

export default HtmlCellRenderer;