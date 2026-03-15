
// Lanczos_basic_operationDlg.h : header file
//

#pragma once
#include "afxwin.h"


// CLanczos_basic_operationDlg dialog
class CLanczos_basic_operationDlg : public CDialogEx
{
// Construction
public:
	CLanczos_basic_operationDlg(CWnd* pParent = NULL);	// standard constructor

// Dialog Data
	enum { IDD = IDD_LANCZOS_BASIC_OPERATION_DIALOG };

	protected:
	virtual void DoDataExchange(CDataExchange* pDX);	// DDX/DDV support


// Implementation
protected:
	HICON m_hIcon;

	void GetParam(int &nIteration, int &nInterval, int &nEigCount, bool &bSelect, bool &bCalcuVector);

	// Generated message map functions
	virtual BOOL OnInitDialog();
	afx_msg void OnSysCommand(UINT nID, LPARAM lParam);
	afx_msg void OnPaint();
	afx_msg HCURSOR OnQueryDragIcon();
	DECLARE_MESSAGE_MAP()
public:
	afx_msg void OnBnClickedButtonBuildCsr();
	afx_msg void OnBnClickedButtonLanczosIteration();
	afx_msg void OnBnClickedButtonMklTest();
	afx_msg void OnBnClickedButtonLanczosIteration2000();
	afx_msg void OnBnClickedButtonCompareMatlabSeorth();
	afx_msg void OnBnClickedButtonMakeSample();
	afx_msg void OnBnClickedButtonCompareMatlabSeorthStop();
	afx_msg void OnBnClickedButtonCompareMatlabMpi();
	afx_msg void OnBnClickedButtonConvertMatrix();
	afx_msg void OnBnClickedButtonLargeHamli();
	afx_msg void OnBnClickedButtonTestNormal();
	CListBox m_listMsg;
	CArray<int, int> m_arrayTestList;
	void AddMsg(CString strMsg);
};
